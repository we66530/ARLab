"""Single-trajectory endpoint MM/GBSA screening, not absolute binding free energy."""
from pathlib import Path
import uuid, json
import numpy as np
import pandas as pd
import mdtraj as md
from rdkit import Chem
from base_md import sha,save
from dynamic import inspect
from chemistry import image

def solute_topology(run,top,n,ids):
    t=top.subset(np.arange(n+len(ids))); mol=Chem.SDMolSupplier(str(Path(run)/'prepared_ligand.sdf'),removeHs=False)[0]
    existing={frozenset((a.index,b.index)) for a,b in t.bonds}
    for b in mol.GetBonds():
        a,z=n+b.GetBeginAtomIdx(),n+b.GetEndAtomIdx()
        if frozenset((a,z)) not in existing: t.add_bond(t.atom(a),t.atom(z))
    return t

def unwrap(x,box,top,n):
    # Single connected receptor and ligand, using bond graph and nearest ligand image.
    adj=[[] for _ in range(len(x))]
    for a,b in top.bonds: adj[a.index].append(b.index); adj[b.index].append(a.index)
    y=x.copy()
    for lo,hi in ((0,n),(n,len(x))):
        seen={lo}; stack=[lo]
        while stack:
            a=stack.pop()
            for b in adj[a]:
                if not lo<=b<hi: raise ValueError('Covalently connected ligand not supported')
                if b not in seen: y[b]=y[a]+image(x[b]-x[a],box); seen.add(b); stack.append(b)
        if len(seen)!=hi-lo: raise ValueError('MM/GBSA currently requires a single connected receptor and ligand')
    # choose lattice translation from nearest atom pair (vectorized by ligand atom)
    best=(float('inf'),None)
    for i in range(n,len(x)):
        raw=y[i]-y[:n]; v=image(raw,box); ds=np.sum(v*v,axis=1); j=int(ds.argmin())
        if ds[j]<best[0]: best=(ds[j],v[j]-raw[j])
    y[n:]+=best[1]; return y

def endpoint(run,root,discard=0,stride=1,max_frames=50,platform='CPU'):
    import openmm as mm
    from openmm import unit as u
    from openmm.app.internal.customgbforces import GBSAOBC2Force
    if platform not in ('CPU','CUDA') or not 1<=max_frames<=500 or discard<0 or stride<1: raise ValueError('Invalid endpoint settings')
    run=Path(run); m,hashes,top,n,ids,_=inspect(run); mh=sha(run/'manifest.json'); syhash=sha(run/'system.xml')
    if syhash!=m['outputs'].get('system.xml'): raise ValueError('System hash mismatch')
    system=mm.XmlSerializer.deserialize((run/'system.xml').read_text()); forces=[f for f in system.getForces() if isinstance(f,mm.NonbondedForce)]
    if any(isinstance(f,mm.CustomNonbondedForce) for f in system.getForces()) or len(forces)!=1 or system.getNumParticles()!=top.n_atoms: raise ValueError('Unsupported nonbonded system')
    nb=forces[0]; N=n+len(ids)
    if nb.getNumParticleParameterOffsets() or nb.getNumExceptionParameterOffsets(): raise ValueError('Alchemical offsets not supported')
    st=solute_topology(run,top,n,ids); ot=st.to_openmm()
    if any(a.element.symbol not in ('H','C','N','O','F','P','S','Cl') for a in ot.atoms()): raise ValueError('Unsupported GB element')
    radii=GBSAOBC2Force.getStandardParameters(ot)
    exceptions=[nb.getExceptionParameters(i) for i in range(nb.getNumExceptions())]
    if any((a<n<=b<N or b<n<=a<N) for a,b,*_ in exceptions): raise ValueError('Cross receptor-ligand exception unsupported')
    ctx=[]; integrators=[]; systems=[]
    try:
        for lo,hi in ((0,N),(0,n),(n,N)):
            s=mm.System(); v=mm.NonbondedForce(); v.setNonbondedMethod(v.NoCutoff); v.setForceGroup(0)
            # OBC2 with ACE surface term, no salt screening. Separate polar and SA not exposed.
            g=GBSAOBC2Force(solventDielectric=78.5,soluteDielectric=1,SA='ACE',kappa=0.0); g.setForceGroup(1)
            for i in range(lo,hi):
                q,sig,eps=nb.getParticleParameters(i); s.addParticle(system.getParticleMass(i)); v.addParticle(q,sig,eps); g.addParticle([q.value_in_unit(u.elementary_charge),*radii[i]])
            for a,b,q,sig,eps in exceptions:
                if lo<=a<hi and lo<=b<hi: v.addException(a-lo,b-lo,q,sig,eps)
            g.finalize(); s.addForce(v); s.addForce(g); systems.append(s); integrators.append(mm.VerletIntegrator(.001)); ctx.append(mm.Context(s,integrators[-1],mm.Platform.getPlatformByName(platform),{'Threads':'4'} if platform=='CPU' else {'Precision':'mixed','DeviceIndex':'0'}))
        expected=m['config']['steps']//m['config']['interval']; selected=np.arange(discard,expected,stride,dtype=int)
        if not len(selected): raise ValueError('No selected frames')
        if len(selected)>max_frames: selected=selected[np.linspace(0,len(selected)-1,max_frames,dtype=int)]
        rows=[]; seen=0
        for q in md.iterload(str(run/'trajectory.dcd'),top=top,chunk=20,atom_indices=np.arange(N)):
            for ix in range(q.n_frames):
                idx=seen+ix
                if idx not in selected: continue
                if q.unitcell_vectors is None or not np.isfinite(q.xyz[ix]).all() or not np.isfinite(q.unitcell_vectors[ix]).all() or np.linalg.det(q.unitcell_vectors[ix])<=0: raise ValueError('Invalid periodic frame')
                y=unwrap(q.xyz[ix],q.unitcell_vectors[ix],st,n); es=[]
                for c,coords in zip(ctx,(y,y[:n],y[n:])):
                    c.setPositions(coords*u.nanometer); es.append([c.getState(getEnergy=True,groups={k}).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole) for k in (0,1)])
                delta=np.asarray(es[0])-es[1]-es[2]
                if not np.isfinite(delta).all(): raise ValueError('Nonfinite endpoint energy')
                rows.append({'frame':idx,'time_ps':(m.get('start_step',0)+(idx+1)*m['config']['interval'])*m['config']['timestep']/1000,'delta_mm_nonbonded_kcal_mol':delta[0],'delta_gbsa_kcal_mol':delta[1],'delta_endpoint_kcal_mol':sum(delta)})
            seen+=q.n_frames
        if seen!=expected or len(rows)!=len(selected) or sha(run/'manifest.json')!=mh or sha(run/'system.xml')!=syhash or any(sha(run/k)!=v for k,v in hashes.items()): raise ValueError('Input changed or frame mismatch')
        out=Path(root)/uuid.uuid4().hex[:16]; out.mkdir(parents=True); df=pd.DataFrame(rows); df.to_csv(out/'energies.csv',index=False)
        save(out/'report.json',{'status':'COMPLETE','source':str(run.resolve()),'manifest_sha256':mh,'system_sha256':syhash,'source_hashes':hashes,'frames':len(df),'mean_kcal_mol':float(df.delta_endpoint_kcal_mol.mean()),'sd_kcal_mol':float(df.delta_endpoint_kcal_mol.std()) if len(df)>1 else None,'method':'single trajectory; original charges/LJ/exceptions; bonded terms cancel; OBC2 mbondi2 ACE, dielectric 1/78.5, zero salt screening, no entropy; approximate endpoint score, not binding free energy','platform':platform,'openmm':mm.__version__,'outputs':{'energies.csv':sha(out/'energies.csv')}}); return out
    finally:
        ctx.clear(); integrators.clear(); systems.clear()

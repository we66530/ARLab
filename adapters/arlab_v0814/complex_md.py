from base_md import *

def run(source,mol,root,c,provenance=None):
    validate(c); source=Path(source).resolve(); root=Path(root)
    if source.suffix.lower()!='.pdb': raise ValueError('PDB only in v0.8.0')
    folder=root/uuid.uuid4().hex[:16]; folder.mkdir(parents=True)
    m={'status':'RUNNING','created':datetime.now(timezone.utc).isoformat(),'source':str(source),'config':c,'forcefields':FF,'scope':'protein-ligand complex; no retained cofactors','provenance':provenance or {}}
    p=folder/'manifest.json'; save(p,m)
    def stage(name): m['stage']=name; save(p,m)
    try:
        import openmm as mm
        from openmm import app, unit as u
        from pdbfixer import PDBFixer
        import numpy as np
        import importlib.metadata as im
        m['versions']={k:im.version(k) for k in ('openmm','pdbfixer','openff-toolkit','openmmforcefields','rdkit')}
        shutil.copyfile(source,folder/'source.pdb'); m['source_sha256']=sha(folder/'source.pdb')
        info=inspect_pdb(folder/'source.pdb'); m['inspection']=info; validate_input(info)
        random.seed(c['seed']); np.random.seed(c['seed'])
        stage('ligand_parameterization')
        from ligand import prepare, parameterize
        from rdkit import Chem
        Chem.MolToMolFile(mol,str(folder/'source_ligand.sdf'))
        ligand, m['ligand_identity']=prepare(mol,c['chemical_state'])
        Chem.MolToMolFile(ligand,str(folder/'prepared_ligand.sdf'))
        gen,ltop,lpos,charges=parameterize(ligand,c['ligand_ff'],folder)
        if c.get('parameterize_only'):
            m['status']='PARAMETERIZED'; m['stage']='done'; m['outputs']={x.name:sha(x) for x in folder.iterdir() if x.is_file() and x.name!='manifest.json'}; return folder,m
        stage('repair')
        random.seed(c['seed']); np.random.seed(c['seed'])
        platform=mm.Platform.getPlatformByName(c['platform'])
        props={'Precision':'mixed','DeviceIndex':'0'} if c['platform']=='CUDA' else {'Threads':'8'}
        m['platform_properties']=props
        fixer=PDBFixer(filename=str(folder/'source.pdb'),platform=platform)
        fixer.findMissingResidues(); m['missing_residues']={str(k):v for k,v in fixer.missingResidues.items()}
        if any(0<k[1]<len(list(list(fixer.topology.chains())[k[0]].residues())) for k in fixer.missingResidues): raise ValueError('Internal missing residues detected; manual repair required')
        fixer.missingResidues={} # do not build terminal or internal missing residues
        fixer.findMissingAtoms(); m['missing_atoms']={str(r):[a.name for a in atoms] for r,atoms in fixer.missingAtoms.items()}; m['missing_terminals']={str(r):a for r,a in fixer.missingTerminals.items()}
        fixer.addMissingAtoms(seed=c['seed'])
        # detect broken peptide backbone before creating the force field
        pos=fixer.positions.value_in_unit(u.nanometer)
        for chain in fixer.topology.chains():
            rs=list(chain.residues())
            for a,b in zip(rs,rs[1:]):
                ca=next(x for x in a.atoms() if x.name=='C'); nb=next(x for x in b.atoms() if x.name=='N')
                if np.linalg.norm(np.asarray(pos[ca.index])-np.asarray(pos[nb.index]))>0.20: raise ValueError(f'Peptide discontinuity {chain.id}:{a.id}-{b.id}; manual repair required')
        ff=app.ForceField(*FF); mod=app.Modeller(fixer.topology,fixer.positions)
        # rebuild hydrogens for the chosen pH; variants are heuristic, not pKa predictions
        mod.delete([a for a in mod.topology.atoms() if a.element==app.element.hydrogen])
        variants=mod.addHydrogens(ff,pH=7.0,platform=platform); m['hydrogen_variants']=variants
        m['protein_atoms']=mod.topology.getNumAtoms()
        ff.registerTemplateGenerator(gen.generator)
        m['ligand_indices']=list(range(m['protein_atoms'],m['protein_atoms']+ltop.getNumAtoms()))
        m['ligand_heavy_indices']=[m['protein_atoms']+a.index for a in ltop.atoms() if a.element!=app.element.hydrogen]
        # Require ligand in the receptor coordinate frame and reject severe starting clashes.
        from scipy.spatial.distance import cdist
        prot=np.asarray(mod.positions.value_in_unit(u.angstrom)); lp=np.asarray(lpos.value_in_unit(u.angstrom)); ph=[a.index for a in mod.topology.atoms() if a.element!=app.element.hydrogen]; lh=[a.index for a in ltop.atoms() if a.element!=app.element.hydrogen]
        distances=cdist(prot[ph],lp[lh]); m['initial_min_heavy_distance_A']=float(distances.min())
        if distances.min()<0.8 or distances.min()>6: raise ValueError('Ligand severely clashes or is outside receptor contact range; inspect pose')
        used={ch.id for ch in mod.topology.chains()}
        chain=next((x for x in "ZYXWVUTSRQPONMLKJIHGFEDCBA" if x not in used),None)
        if chain is None: raise ValueError("No unique ligand chain ID")
        list(ltop.chains())[0].id=chain
        mod.add(ltop,lpos)
        stage('solvation'); mod.addSolvent(ff,model='tip3p',padding=c['padding']*u.nanometer,ionicStrength=c['salt']*u.molar,neutralize=True)
        m['total_atoms']=mod.topology.getNumAtoms()
        estimated=12*m['total_atoms']*(c['steps']//c['interval'])
        m['estimated_trajectory_bytes']=estimated
        if estimated>2_000_000_000 or estimated*2>shutil.disk_usage(folder).free: raise ValueError('Trajectory exceeds 2 GB limit or available disk budget; increase report interval')
        with open(folder/'topology.pdb','w') as f: app.PDBFile.writeFile(mod.topology,mod.positions,f,keepIds=True)
        system=ff.createSystem(mod.topology,nonbondedMethod=app.PME,nonbondedCutoff=1.0*u.nanometer,constraints=app.HBonds,rigidWater=True)
        nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
        actual=np.array([nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge) for i in m['ligand_indices']])
        if not np.allclose(actual,charges,atol=1e-4): raise ValueError('Complex ligand charge mismatch')
        from production import protocol
        plan=protocol(c); restraint=None
        if plan:
            m['equilibration_protocol']=plan
            restraint=mm.CustomExternalForce('0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2')
            restraint.addGlobalParameter('k',0.0)  # zero default in serialized production system
            for name in ('x0','y0','z0'): restraint.addPerParticleParameter(name)
            coords=mod.positions.value_in_unit(u.nanometer)
            for a in mod.topology.atoms():
                if a.index<m['protein_atoms']+len(m['ligand_indices']) and a.element!=app.element.hydrogen: restraint.addParticle(a.index,coords[a.index])
            system.addForce(restraint)
        temp=c['temperature']*u.kelvin; dt=c['timestep']*u.femtoseconds
        integrator=mm.LangevinMiddleIntegrator(temp,1/u.picosecond,dt); integrator.setRandomNumberSeed(c['seed'])
        sim=app.Simulation(mod.topology,system,integrator,platform,props); sim.context.setPositions(mod.positions)
        if plan: sim.context.setParameter('k',5*418.4)
        stage('minimization'); sim.minimizeEnergy(maxIterations=2000)
        def snapshot(name):
            state=sim.context.getState(getPositions=True,getEnergy=True,enforcePeriodicBox=False)
            energy=state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
            if not math.isfinite(energy): raise RuntimeError('Nonfinite energy')
            sim.topology.setPeriodicBoxVectors(state.getPeriodicBoxVectors())
            with open(folder/name,'w') as f: app.PDBFile.writeFile(sim.topology,state.getPositions(),f,keepIds=True)
            return energy
        m['minimized_energy_kj_mol']=snapshot('minimized.pdb'); sim.context.setVelocitiesToTemperature(temp,c['seed'])
        stage('NVT'); sim.step(c['nvt'])
        barostat=mm.MonteCarloBarostat(1*u.bar,temp,25); barostat.setRandomNumberSeed(c['seed']+1); system.addForce(barostat); sim.context.reinitialize(preserveState=True)
        if plan:
            for k in plan['restraints_kcal_mol_A2']:
                stage('NPT_restraint_'+str(k)); sim.context.setParameter('k',k*418.4); sim.step(plan['npt_steps_each'])
            # Keep the force structurally present but inactive for checkpoint compatibility.
            sim.context.setParameter('k',0.0)
            m['production_restraint_k_kj_mol_nm2']=0.0
        else:
            stage('NPT'); sim.step(c['npt'])
        snapshot('equilibrated.pdb')
        (folder/'system.xml').write_text(mm.XmlSerializer.serialize(system)); (folder/'integrator.xml').write_text(mm.XmlSerializer.serialize(integrator))
        stage('production'); sim.currentStep=0; sim.context.setTime(0*u.picosecond)
        sim.reporters.append(app.DCDReporter(str(folder/'trajectory.dcd'),c['interval'],enforcePeriodicBox=False))
        sim.reporters.append(app.StateDataReporter(str(folder/'state.csv'),c['interval'],step=True,time=True,potentialEnergy=True,kineticEnergy=True,temperature=True,volume=True,density=True,separator=','))
        t=time.perf_counter(); sim.step(c['steps']); elapsed=time.perf_counter()-t
        m['production_seconds']=elapsed; m['production_ps']=c['steps']*c['timestep']/1000; m['ns_per_day']=m['production_ps']/1000*86400/elapsed
        m['final_energy_kj_mol']=snapshot('final.pdb'); sim.saveCheckpoint(str(folder/'checkpoint.chk')); sim.saveState(str(folder/'state.xml'))
        # close reporter streams before hashing
        sim.reporters.clear()
        m['outputs']={x.name:sha(x) for x in folder.iterdir() if x.is_file() and x.name not in ('manifest.json','manifest.tmp')}; m['status']='COMPLETE'; m['stage']='done'
    except Exception as e:
        import traceback
        m['status']='FAILED'; m['error']=str(e); (folder/'error.log').write_text(traceback.format_exc())
    finally: save(p,m)
    return folder,m


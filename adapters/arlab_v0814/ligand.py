from pathlib import Path
import json
import numpy as np
from rdkit import Chem
from base_md import sha
KGN=Chem.MolFromSmiles('O=C(O)c1ccccc1C(=O)Nc1ccc(-c2ccccc2)cc1')

def load_pose(run, index):
    run=Path(run); m=json.loads((run/'manifest.json').read_text())
    if m.get('status')!='DOCKING_COMPLETED': raise ValueError('Incomplete docking run')
    for name in ('protein.pdb','receptor.pdbqt','ligand.pdbqt'):
        if sha(run/name)!=m['inputs'][name]['sha256']: raise ValueError('Input hash mismatch: '+name)
    for name in ('poses.sdf','poses.pdbqt'):
        if sha(run/name)!=m['outputs'][name]: raise ValueError('Output hash mismatch: '+name)
    poses=list(Chem.SDMolSupplier(str(run/'poses.sdf'),removeHs=False))
    if not poses or any(x is None for x in poses) or len(poses)!=len(m['results']): raise ValueError('Invalid pose records')
    if not 1<=index<=len(poses): raise ValueError('Invalid pose index')
    return run/'protein.pdb',poses[index-1],m

def prepare(m, state='preserve'):
    m=Chem.RemoveHs(Chem.Mol(m)); before=Chem.MolToInchiKey(m)
    if len(Chem.GetMolFrags(m))!=1 or m.GetNumConformers()!=1 or not m.GetConformer().Is3D(): raise ValueError('Single 3D molecular component required')
    xyz=m.GetConformer().GetPositions().copy()
    if not np.isfinite(xyz).all(): raise ValueError('Nonfinite coordinates')
    if state=='kgn_carboxylate':
        if Chem.MolToSmiles(m)!=Chem.MolToSmiles(KGN): raise ValueError('Carboxylate mode requires exact neutral Kartogenin identity')
        hits=m.GetSubstructMatches(Chem.MolFromSmarts('[CX3](=O)[OX2H1]'))
        if len(hits)!=1: raise ValueError('Expected exactly one carboxylic acid')
        atom=m.GetAtomWithIdx(hits[0][2]); atom.SetFormalCharge(-1); atom.SetNumExplicitHs(0); atom.SetNoImplicit(True); Chem.SanitizeMol(m)
    elif state!='preserve': raise ValueError('Unknown chemical state')
    m=Chem.AddHs(m,addCoords=True)
    if not np.allclose(m.GetConformer().GetPositions()[:len(xyz)],xyz,atol=1e-8): raise ValueError('Heavy atom coordinates changed')
    return m,{'source_inchikey':before,'prepared_inchikey':Chem.MolToInchiKey(m),'smiles':Chem.MolToSmiles(Chem.RemoveHs(m)), 'formal_charge':Chem.GetFormalCharge(m),'chemical_state':state}

def parameterize(m, choice, folder):
    from openff.toolkit import Molecule
    from openff.toolkit.utils import AmberToolsToolkitWrapper, RDKitToolkitWrapper, ToolkitRegistry
    from openff.units import unit
    from openmmforcefields.generators import SMIRNOFFTemplateGenerator, GAFFTemplateGenerator
    from openmm import app, unit as u, NonbondedForce, XmlSerializer
    off=Molecule.from_rdkit(m,allow_undefined_stereo=False,hydrogens_are_explicit=True)
    registry=ToolkitRegistry([RDKitToolkitWrapper(),AmberToolsToolkitWrapper()])
    # Charge conformer generated separately; docking coordinates never replaced.
    charge_mol=Molecule(off); charge_mol.generate_conformers(n_conformers=1,toolkit_registry=registry)
    charge_mol.assign_partial_charges('am1bcc',use_conformers=charge_mol.conformers,toolkit_registry=registry)
    off.partial_charges=charge_mol.partial_charges
    charges=np.asarray(off.partial_charges.m_as(unit.elementary_charge))
    if not np.isfinite(charges).all() or abs(charges.sum()-Chem.GetFormalCharge(m))>1e-4 or not np.any(abs(charges)>1e-6): raise ValueError('Invalid AM1-BCC charges')
    cls=SMIRNOFFTemplateGenerator if choice=='openff-2.2.1' else GAFFTemplateGenerator
    if choice not in ('openff-2.2.1','gaff-2.11'): raise ValueError('Unknown force field')
    gen=cls(molecules=[off],forcefield=choice,cache=str(folder/'ligand_templates.json'))
    top=off.to_topology().to_openmm(); res=list(top.residues())
    if len(res)!=1: raise ValueError('Expected one ligand residue')
    res[0].name='LIG'
    for a in top.atoms(): a.name=f'{a.element.symbol}{a.index+1}'
    xyz=np.asarray(off.conformers[0].m_as(unit.angstrom))
    if not np.allclose(xyz,m.GetConformer().GetPositions(),atol=1e-6): raise ValueError('OpenFF coordinate order changed')
    pos=xyz*u.angstrom
    ff=app.ForceField(); ff.registerTemplateGenerator(gen.generator)
    sys=ff.createSystem(top,nonbondedMethod=app.NoCutoff)
    if sys.getNumParticles()!=len(charges): raise ValueError('Ligand particle count mismatch')
    nb=next(f for f in sys.getForces() if isinstance(f,NonbondedForce))
    actual=np.array([nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge) for i in range(len(charges))])
    if not np.allclose(actual,charges,atol=1e-4): raise ValueError('Assigned charges differ from system charges')
    (folder/'ligand_system.xml').write_text(XmlSerializer.serialize(sys))
    np.savetxt(folder/'ligand_charges.csv',np.c_[np.arange(len(charges)),charges],delimiter=',',header='atom_index,charge_e',comments='')
    return gen,top,pos,charges

"""Qualitative candidate registry; no unmeasured numerical constants implied."""
from dataclasses import dataclass
from itertools import combinations
import unittest

@dataclass(frozen=True)
class Material:
    formula: str
    properties: tuple[str, ...]
    role: str
    source: str = ''

MATERIALS = {
 'magnetite': Material('Fe3O4', ('ferrimagnetic','magnetostrictive','charge_order'), 'active', 'https://pubmed.ncbi.nlm.nih.gov/38900799/'),
 'bismuth': Material('Bi', ('diamagnetic','spin_orbit','semimetal'), 'active', 'https://doi.org/10.1103/hptx-pw9s'),
 'bismuth_ferrite': Material('BiFeO3', ('ferroelectric','magnetic_order','magnetoelectric'), 'active', 'https://doi.org/10.1038/s41467-024-47232-5'),
 'zinc': Material('Zn', ('diamagnetic','conductive'), 'control'),
 'zinc_oxide': Material('ZnO', ('piezoelectric','semiconductor'), 'active', 'https://doi.org/10.3390/app13148378'),
 'aluminium': Material('Al', ('conductive','paramagnetic','cryogenic_superconductor'), 'structure'),
 'diamond_nv': Material('C:NV', ('spin_sensor','optical_spin_control'), 'sensor', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC13644766/'),
 'graphene': Material('C', ('conductive','quantum_transport'), 'interface'),
 'graphite': Material('C', ('diamagnetic','anisotropic'), 'control'),
 'ybco': Material('YBa2Cu3O7-x', ('superconductor','flux_pinning'), 'active'),
 'bismuth_telluride': Material('Bi2Te3', ('topological','spin_orbit'), 'active'),
 'antimony': Material('Sb', ('semimetal','spin_orbit'), 'interface'),
 'gallium': Material('Ga', ('conductive','low_melting'), 'control'),
 'copper': Material('Cu', ('conductive','diamagnetic'), 'control'),
}

def enumerate_pairs():
    """All unordered pairs; mechanistic tags, not gravity likelihood scores."""
    out=[]
    for a,b in combinations(sorted(MATERIALS),2):
        x,y=MATERIALS[a],MATERIALS[b]; p=set(x.properties+y.properties)
        tags=[]
        if 'magnetostrictive' in p and 'piezoelectric' in p: tags.append('strain_mediated_ME')
        if 'ferrimagnetic' in p and 'diamagnetic' in p: tags.append('contrasting_magnetic_response')
        if 'spin_sensor' in p and p.intersection({'magnetic_order','ferrimagnetic'}): tags.append('spin_metrology')
        if 'magnetoelectric' in p: tags.append('intrinsic_ME_candidate')
        if 'spin_orbit' in p and 'quantum_transport' in p: tags.append('interface_transport')
        out.append({'materials':[a,b], 'tags':tags, 'gravity_evidence':False})
    return out

class Tests(unittest.TestCase):
    def test_pairs(self):
        rows=enumerate_pairs(); self.assertEqual(len(rows),91); self.assertEqual(len({tuple(r['materials']) for r in rows}),91)
    def test_no_gravity_claim(self): self.assertFalse(any(r['gravity_evidence'] for r in enumerate_pairs()))
    def test_primary(self): self.assertTrue({'bismuth','magnetite','bismuth_ferrite','zinc_oxide','aluminium','zinc'}.issubset(MATERIALS))
    def test_strain_pair(self): self.assertIn('strain_mediated_ME',next(r['tags'] for r in enumerate_pairs() if r['materials']==['magnetite','zinc_oxide']))

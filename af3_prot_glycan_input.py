import sys
import json
import math
import argparse
from collections import defaultdict

# Standard Amino Acids
AA_MAP = {
    'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
    'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LYS': 'K', 'LEU': 'L',
    'MET': 'M', 'ASN': 'N', 'PRO': 'P', 'GLN': 'Q', 'ARG': 'R',
    'SER': 'S', 'THR': 'T', 'VAL': 'V', 'TRP': 'W', 'TYR': 'Y'
}

# Exhaustive list of wwPDB Monosaccharide CCD Codes
GLYCAN_CCDS = {
    # Glucosamines & Galactosamines
    'NAG', 'NDG', 'NGA', 'A2G', 'NPA', 'LCA', 'SGC', 
    # Standard Hexoses (Glucose, Mannose, Galactose, etc.)
    'GLC', 'BGC', 'MAN', 'BMA', 'GAL', 'GLA', 'ALL', 'ALT', 'GUL', 'IDO', 'TAL',
    # Fucose & Rhamnose (Deoxy sugars)
    'FUC', 'FCA', 'RHA', 'RAM', 'QUI', 'DDA', 'DDF', 'DDG', 'DDN', 'ABE', 'TYV', 'COL',
    # Sialic Acids
    'SIA', 'NAN', 'NGC', 'KDO', 'KDQ', 'KDN',
    # Pentoses (Xylose, Arabinose, Ribose, etc.)
    'XYL', 'XYS', 'ARA', 'ARE', 'RIB', 'BDR', 'LYX',
    # Uronic Acids
    'GCU', 'BDP', 'GLCUA', 'GALUA', 'MANUA', 'IDR',
    # Common modifications and other rare sugars
    'FRU', 'BDF', 'SUC', 'TRE', 'MAL', 'CEL', 'LMT', 'BMA', 'AFL', 'AGL', 
    'AAL', 'TTP', 'RMP', 'RIB', 'AXX', 'BXX', 'CXX', 'DXX', 'EXX', 'FXX',
    'GTR', 'LXC', 'XLF', 'XLS', 'XLT', 'XLU', 'XLV', 'XLW', 'XLX', 'XLY',
    'Z6I', 'Z6J', 'Z6K', 'Z6L', 'Z6M', 'Z6N', 'Z6O', 'Z6P', 'Z6Q', 'Z6R',
    'A2G', 'A6G', 'E1X', 'E2X', 'E3X', 'E4X', 'E5X', 'E6X', 'E7X', 'E8X',
    'MUB', 'MUC', 'MUD', 'MUE', 'MUF', 'MUG', 'MUH', 'MUI', 'MUJ', 'MUK',
    'MUR', 'BM3', 'BM4', 'BM7', 'BM8', 'CBI', 'CBQ', 'CBR', 'CBS', 'CBT',
    'GU0', 'GU1', 'GU2', 'GU3', 'GU4', 'GU5', 'GU6', 'GU7', 'GU8', 'GU9'
}

def calc_distance(coord1, coord2):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(coord1, coord2)))

def parse_pdb(pdb_file):
    atoms = []
    with open(pdb_file, 'r') as f:
        for line in f:
            if line.startswith('ATOM  ') or line.startswith('HETATM'):
                res_name = line[17:20].strip()
                if res_name in AA_MAP or res_name in GLYCAN_CCDS:
                    atoms.append({
                        'name': line[12:16].strip(),
                        'res_name': res_name,
                        'chain_id': line[21],
                        'res_seq': int(line[22:26].strip()),
                        'coord': (float(line[30:38].strip()), float(line[38:46].strip()), float(line[46:54].strip()))
                    })
    return atoms

def build_af3_json(atoms, job_name, bond_threshold=1.65):
    residues = defaultdict(list)
    for atom in atoms:
        res_key = (atom['chain_id'], atom['res_seq'], atom['res_name'])
        residues[res_key].append(atom)
        
    protein_res = {k: v for k, v in residues.items() if k[2] in AA_MAP}
    glycan_res = {k: v for k, v in residues.items() if k[2] in GLYCAN_CCDS}

    atom_bonds = []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            a1, a2 = atoms[i], atoms[j]
            if a1['chain_id'] == a2['chain_id'] and a1['res_seq'] == a2['res_seq']:
                continue
            if calc_distance(a1['coord'], a2['coord']) <= bond_threshold:
                atom_bonds.append((a1, a2))

    glycan_adj = defaultdict(set)
    for a1, a2 in atom_bonds:
        k1 = (a1['chain_id'], a1['res_seq'], a1['res_name'])
        k2 = (a2['chain_id'], a2['res_seq'], a2['res_name'])
        if k1 in glycan_res and k2 in glycan_res:
            glycan_adj[k1].add(k2)
            glycan_adj[k2].add(k1)
            
    visited = set()
    glycan_trees = []
    for g_key in glycan_res.keys():
        if g_key not in visited:
            comp = []
            queue = [g_key]
            visited.add(g_key)
            while queue:
                curr = queue.pop(0)
                comp.append(curr)
                for neighbor in glycan_adj[curr]:
                    if neighbor not in visited:
                        visited.add(neighbor)
                        queue.append(neighbor)
            comp.sort(key=lambda x: (x[0], x[1]))
            glycan_trees.append(comp)

    af3_sequences = []
    res_index_map = {} 
    
    protein_chains = defaultdict(list)
    for p_key in protein_res.keys():
        protein_chains[p_key[0]].append(p_key)
        
    for c_id, keys in sorted(protein_chains.items()):
        keys.sort(key=lambda x: x[1])
        seq = "".join([AA_MAP.get(k[2], 'X') for k in keys])
        for i, k in enumerate(keys):
            res_index_map[k] = (c_id, i + 1)
        af3_sequences.append({"protein": {"id": c_id, "sequence": seq}})
        
    for idx, tree in enumerate(glycan_trees):
        af3_id = f"Glycan_{idx + 1}"
        ccd_codes = []
        for i, k in enumerate(tree):
            ccd_codes.append(k[2])
            res_index_map[k] = (af3_id, i + 1) 
        af3_sequences.append({"ligand": {"id": af3_id, "ccdCodes": ccd_codes}})

    bonded_atom_pairs = []
    seen_bonds = set()
    
    for a1, a2 in atom_bonds:
        k1 = (a1['chain_id'], a1['res_seq'], a1['res_name'])
        k2 = (a2['chain_id'], a2['res_seq'], a2['res_name'])
        
        if k1 in protein_res and k2 in protein_res:
            continue
            
        af3_id1, idx1 = res_index_map[k1]
        af3_id2, idx2 = res_index_map[k2]
        
        bond = [[af3_id1, idx1, a1['name']], [af3_id2, idx2, a2['name']]]
        
        b_hash = tuple(sorted([tuple(bond[0]), tuple(bond[1])]))
        if b_hash not in seen_bonds:
            seen_bonds.add(b_hash)
            bonded_atom_pairs.append(bond)

    af3_json = {
        "name": job_name,
        "modelSeeds": [1],
        "sequences": af3_sequences,
        "dialect": "alphafold3",
        "version": 4
    }
    
    if bonded_atom_pairs:
        af3_json["bondedAtomPairs"] = bonded_atom_pairs
        
    return af3_json

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Extract proteins and glycans into an AF3 JSON.")
    parser.add_argument("pdb_file")
    parser.add_argument("--out", "-o", default="af3_input.json")
    parser.add_argument("--name", "-n", default="My_Complex")
    parser.add_argument("--dist", "-d", type=float, default=1.65)
    
    args = parser.parse_args()
    atoms = parse_pdb(args.pdb_file)
    af3_json = build_af3_json(atoms, args.name, args.dist)
    
    with open(args.out, 'w') as f:
        json.dump(af3_json, f, indent=2)

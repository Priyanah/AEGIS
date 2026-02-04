import os
import json
from typing import Dict, List

try:
    from Bio.PDB import PDBParser, DSSP
    BIOPYTHON_AVAILABLE = True
except ImportError:
    BIOPYTHON_AVAILABLE = False
    print("  BioPython not installed. Limited validation available.")


# =====================================================
# SECONDARY STRUCTURE ANALYSIS
# =====================================================
def analyze_secondary_structure(pdb_file: str) -> Dict:
    """
    Calculate secondary structure content using DSSP.
    Requires: pip install biopython dssp
    """
    
    if not BIOPYTHON_AVAILABLE:
        return {'error': 'BioPython not available'}
    
    try:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', pdb_file)
        model = structure[0]
        
        dssp = DSSP(model, pdb_file, dssp='mkdssp')
        
        ss_counts = {'H': 0, 'E': 0, 'C': 0}  # Helix, Sheet, Coil
        
        for residue in dssp:
            ss = residue[2]
            if ss in ['H', 'G', 'I']:  # All helix types
                ss_counts['H'] += 1
            elif ss in ['E', 'B']:  # Sheet
                ss_counts['E'] += 1
            else:
                ss_counts['C'] += 1
        
        total = sum(ss_counts.values())
        
        return {
            'helix_percentage': (ss_counts['H'] / total) * 100,
            'sheet_percentage': (ss_counts['E'] / total) * 100,
            'coil_percentage': (ss_counts['C'] / total) * 100,
            'total_residues': total
        }
        
    except Exception as e:
        return {'error': str(e)}


# =====================================================
# GEOMETRIC ANALYSIS
# =====================================================
def calculate_radius_of_gyration(pdb_file: str) -> float:
    """Calculate compactness metric."""
    
    if not BIOPYTHON_AVAILABLE:
        return 0.0
    
    try:
        from Bio.PDB import PDBParser
        import numpy as np
        
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', pdb_file)
        
        # Get all CA atoms
        ca_atoms = [atom for atom in structure.get_atoms() if atom.get_name() == 'CA']
        
        if not ca_atoms:
            return 0.0
        
        # Calculate center of mass
        coords = np.array([atom.get_coord() for atom in ca_atoms])
        center = coords.mean(axis=0)
        
        # Calculate Rg
        distances = np.sqrt(((coords - center) ** 2).sum(axis=1))
        rg = np.sqrt((distances ** 2).mean())
        
        # Convert numpy.float64 to Python float
        return float(round(rg, 2))
        
    except Exception:
        return 0.0


# =====================================================
# VALIDATION REPORT
# =====================================================
def validate_candidates():
    """
    Run comprehensive validation on all designed candidates.
    """
    
    print("\n" + "="*70)
    print(" AEGIS VALIDATION MODULE")
    print("="*70 + "\n")
    
    # Load candidates
    try:
        with open("design_results/candidates.json", encoding='utf-8') as f:
            data = json.load(f)
        candidates = data['candidates']
    except FileNotFoundError:
        print(" No candidates found. Run designer first.")
        return
    
    print(f" Validating {len(candidates)} candidates...\n")
    
    validated_results = []
    
    for i, candidate in enumerate(candidates, 1):
        print(f"Candidate {i}/{len(candidates)}: {candidate['name']}")
        
        pdb_file = candidate['pdb_file']
        
        if not os.path.exists(pdb_file):
            print(f"    PDB file not found\n")
            continue
        
        # Secondary structure
        ss_analysis = analyze_secondary_structure(pdb_file)
        
        if 'error' not in ss_analysis:
            print(f"   α-helix: {ss_analysis['helix_percentage']:.1f}%")
            print(f"   β-sheet: {ss_analysis['sheet_percentage']:.1f}%")
            print(f"   Coil:    {ss_analysis['coil_percentage']:.1f}%")
        
        # Compactness
        rg = calculate_radius_of_gyration(pdb_file)
        if rg > 0:
            print(f"   Rg: {rg} Å")
        
        validated_results.append({
            'name': candidate['name'],
            'sequence': candidate['sequence'],
            'length': int(candidate['length']),
            'pLDDT': float(candidate['pLDDT']),
            'estimated_dG': float(candidate['estimated_dG']),
            'pdb_file': candidate['pdb_file'],
            'iteration': int(candidate['iteration']),
            'secondary_structure': {
                k: float(v) if isinstance(v, (float, int)) else v 
                for k, v in ss_analysis.items()
            } if 'error' not in ss_analysis else ss_analysis,
            'radius_of_gyration': float(rg) if rg > 0 else None
        })
        
        print()
    
    # Save extended results
    with open("design_results/validated_candidates.json", "w", encoding='utf-8') as f:
        json.dump(validated_results, f, indent=2)
    
    print(" Validation complete")
    print(" Saved: design_results/validated_candidates.json\n")


if __name__ == "__main__":
    validate_candidates()
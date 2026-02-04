import os
import subprocess
import json

def dock_candidate(candidate_pdb, target_pdb="target_6VXX.pdb"):
    """
    Run AutoDock Vina docking
    """
    # Prepare receptor
    # Prepare ligand  
    # Run docking
    # Parse scores
    
    # Returns: binding affinity in kcal/mol
    pass

def dock_all_candidates():
    """Dock all designed candidates to target."""
    
    with open("design_results/validated_candidates.json") as f:
        candidates = json.load(f)
    
    results = []
    
    for c in candidates:
        score = dock_candidate(c['pdb_file'])
        results.append({
            **c,
            'docking_score': score
        })
    
    # Save re-ranked by docking score
    results_sorted = sorted(results, key=lambda x: x['docking_score'])
    
    with open("design_results/docked_candidates.json", "w", encoding='utf-8') as f:
        json.dump(results_sorted, f, indent=2)
    
    print(f"Top candidate by docking: {results_sorted[0]['name']}")
import os
import sys
import json
import re
import time
import requests
from typing import Dict, List, Optional
from dotenv import load_dotenv
from google import genai

load_dotenv()

# =====================================================
# CONFIGURATION
# =====================================================
API_KEY = os.environ.get("GEMINI_API_KEY")
if not API_KEY:
    raise RuntimeError(" GEMINI_API_KEY not found")

client = genai.Client(api_key=API_KEY)


# Physics constants
PLDDT_THRESHOLD = 70.0  # Minimum confidence for accepting structures
MAX_ITERATIONS = 100
TARGET_CANDIDATES = 10


# =====================================================
# LOAD TARGET DATA
# =====================================================
def load_target_data() -> Optional[Dict]:
    """Load analyzed target from stage 1."""
    
    try:
        with open("analyzed_targets/target_metadata.json") as f:
            metadata = json.load(f)
        
        with open("analyzed_targets/target_sequence.txt") as f:
            sequence = f.read().strip()
        
        if not metadata.get('validated'):
            print(" Target data not validated. Re-run analyzer.")
            return None
        
        return {
            **metadata,
            'sequence': sequence
        }
        
    except FileNotFoundError:
        print(" Target data not found. Run pathogen analyzer first.")
        return None
    except Exception as e:
        print(f" Failed to load target data: {e}")
        return None


# =====================================================
# JSON EXTRACTION (FAULT-TOLERANT)
# =====================================================
def extract_json(text: str) -> Optional[Dict]:
    """Surgical JSON extraction from LLM output."""
    
    try:
        # Try direct parse first
        return json.loads(text)
    except:
        pass
    
    # Extract JSON block
    match = re.search(r"\{[^{}]*(?:\{[^{}]*\}[^{}]*)*\}", text, re.DOTALL)
    if match:
        try:
            return json.loads(match.group(0))
        except:
            pass
    
    return None


# =====================================================
# DESIGN CONSTRAINTS
# =====================================================
DESIGN_RULES = {
    "min_length": 50,
    "max_length": 80,
    "hydrophobic_residues": set("LIVFMWY"),
    "charged_residues": set("KRDE"),
    "polar_residues": set("STNQ"),
    "forbidden_patterns": ["GGG", "PPP", "KKKK", "DDDD"],
}


def validate_sequence_design(sequence: str) -> tuple[bool, str]:
    """
    Pre-flight checks before structure prediction.
    
    Returns:
        (is_valid, error_message)
    """
    
    # Length check
    if not (DESIGN_RULES["min_length"] <= len(sequence) <= DESIGN_RULES["max_length"]):
        return False, f"Length {len(sequence)} outside range {DESIGN_RULES['min_length']}-{DESIGN_RULES['max_length']}"
    
    # Character check
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    invalid = set(sequence) - valid_aa
    if invalid:
        return False, f"Invalid amino acids: {invalid}"
    
    # Pattern check
    for pattern in DESIGN_RULES["forbidden_patterns"]:
        if pattern in sequence:
            return False, f"Forbidden pattern detected: {pattern}"
    
    # Composition check
    hydrophobic_count = sum(1 for aa in sequence if aa in DESIGN_RULES["hydrophobic_residues"])
    hydrophobic_ratio = hydrophobic_count / len(sequence)
    
    if hydrophobic_ratio < 0.2 or hydrophobic_ratio > 0.6:
        return False, f"Hydrophobic ratio {hydrophobic_ratio:.2f} outside reasonable range"
    
    return True, "OK"


# =====================================================
# AI DESIGNER AGENT
# =====================================================
def design_candidate(iteration: int, target_data: Dict, history: str) -> Optional[Dict]:
    """
    Generate protein binder candidate using constrained design principles.
    """
    
    # Get target context (first 200 AA to keep prompt manageable)
    target_snippet = target_data['sequence'][:200]
    
    prompt = f"""
        You are AEGIS, a computational protein designer.

        TARGET INFORMATION:
        - Virus: {target_data['virus_name']}
        - Protein: {target_data['target_protein']}
        - UniProt: {target_data['uniprot_id']}
        - Target sequence (first 200 AA):
        {target_snippet}

        DESIGN OBJECTIVE:
        Design a MINI-BINDER (50-80 amino acids) that can potentially bind to this target.

        MANDATORY DESIGN PRINCIPLES:
        1. Length: Exactly 50-80 amino acids
        2. Secondary structure: Favor alpha-helices (most stable, highest pLDDT)
        3. Hydrophobic core: Include 30-50% hydrophobic residues (L, I, V, F, M, W, Y)
        4. Surface charges: Balance positive (K, R) and negative (D, E) residues
        5. Avoid: Polyglycine (GGG), polyproline (PPP), excessive charge clusters

        DESIGN STRATEGY:
        - Look for charged or hydrophobic patches on the target sequence
        - Design complementary binding interface
        - Prioritize structural stability over immediate binding strength
        - Be conservative: weak binding is better than no structure

        ITERATION {iteration} CONTEXT:
        Previous attempts: {history if history else "None"}

        OUTPUT FORMAT (strict JSON):
        {{
            "name": "AEGIS_V{iteration:03d}",
            "sequence": "YOUR_50_TO_80_AA_SEQUENCE_HERE",
            "length": XX,
            "estimated_dG_kcal_mol": -X.X,
            "design_rationale": "Explain your design choices: what residues bind where, why this should fold well, etc."
        }}

        CRITICAL: Be realistic about binding estimates. Start around -5 to -7 kcal/mol for early iterations.
        """
    
    try:
        response = client.models.generate_content(
            model="gemini-2.0-flash",
            contents=prompt
        )
        
        result = extract_json(response.text)
        
        if not result:
            return None
        
        # Validate required fields
        required = ['name', 'sequence', 'length', 'estimated_dG_kcal_mol', 'design_rationale']
        if not all(field in result for field in required):
            return None
        
        # Validate sequence
        is_valid, error = validate_sequence_design(result['sequence'])
        if not is_valid:
            print(f"    Design validation failed: {error}")
            return None
        
        return result
        
    except Exception as e:
        print(f"    Design generation failed: {e}")
        return None


# =====================================================
# STRUCTURE PREDICTION (ESMFold)
# =====================================================
def predict_structure(sequence: str, name: str) -> Optional[str]:
    """
    Call ESMFold API for structure prediction.
    
    Returns:
        Path to PDB file or None if failed
    """
    
    print(f"   Predicting structure via ESMFold...")
    
    url = "https://api.esmatlas.com/foldSequence/v1/pdb/"
    
    try:
        response = requests.post(url, data=sequence, timeout=60)
        
        if response.status_code != 200:
            print(f"    ESMFold API error: {response.status_code}")
            return None
        
        pdb_content = response.text
        
        if "ATOM" not in pdb_content:
            print(f"    Invalid PDB returned")
            return None
        
        # Save structure
        os.makedirs("structures", exist_ok=True)
        pdb_path = f"structures/{name}.pdb"
        
        with open(pdb_path, "w") as f:
            f.write(pdb_content)
        
        print(f" Structure saved: {pdb_path}")
        return pdb_path
        
    except requests.Timeout:
        print(f"    ESMFold timeout (sequence too long?)")
        return None
    except Exception as e:
        print(f"    Structure prediction failed: {e}")
        return None


# =====================================================
# STRUCTURE VALIDATION
# =====================================================
def extract_plddt(pdb_file: str) -> float:
    """
    Extract pLDDT confidence score from ESMFold PDB.
    ESMFold stores pLDDT in the B-factor column.
    """
    
    scores = []
    
    try:
        with open(pdb_file) as f:
            for line in f:
                if line.startswith("ATOM"):
                    # B-factor is in columns 60-66
                    b_factor = float(line[60:66].strip())
                    scores.append(b_factor)
        
        if not scores:
            return 0.0
        
        avg_score = sum(scores) / len(scores)
        
        # ESMFold returns pLDDT in range 0-100
        # Some versions return 0-1, normalize if needed
        if avg_score <= 1.0:
            avg_score *= 100.0
        
        return round(avg_score, 2)
        
    except Exception as e:
        print(f"    pLDDT extraction failed: {e}")
        return 0.0


def validate_structure(pdb_file: str) -> Dict:
    """
    Multi-metric structure quality control.
    """
    
    plddt = extract_plddt(pdb_file)
    
    # Additional checks can be added here:
    # - Secondary structure content (requires DSSP)
    # - Radius of gyration
    # - Clash detection
    
    passes_qc = plddt >= PLDDT_THRESHOLD
    
    return {
        'pLDDT': plddt,
        'passes_qc': passes_qc,
        'threshold': PLDDT_THRESHOLD
    }


# =====================================================
# MAIN DESIGN LOOP
# =====================================================
def autonomous_design_loop():
    """
    Fully autonomous protein design pipeline.
    """
    
    print("\n" + "="*70)
    print(" AEGIS DESIGNER ENGINE v2.0")
    print("="*70 + "\n")
    
    # Load target
    target_data = load_target_data()
    if not target_data:
        return False
    
    print(f" Target: {target_data['virus_name']}")
    print(f" Protein: {target_data['target_protein']} ({target_data['sequence_length']} AA)")
    print(f" Source: UniProt {target_data['uniprot_id']}\n")
    
    # Design loop
    candidates = []
    history = ""
    
    print(f" Starting design iterations (max {MAX_ITERATIONS})...")
    print(f" Target: {TARGET_CANDIDATES} validated candidates\n")
    
    for iteration in range(1, MAX_ITERATIONS + 1):
        
        print(f"{'─'*70}")
        print(f"ITERATION {iteration}/{MAX_ITERATIONS}")
        print(f"{'─'*70}")
        
        # Design
        candidate = design_candidate(iteration, target_data, history)
        
        if not candidate:
            print("    Design failed\n")
            history += f"Iter {iteration}: Design generation failed\n"
            time.sleep(1)  # Rate limiting
            continue
        
        print(f"    Designed: {candidate['name']}")
        print(f"    Length: {candidate['length']} AA")
        print(f"    Rationale: {candidate['design_rationale'][:100]}...")
        
        # Predict structure
        pdb_file = predict_structure(candidate['sequence'], candidate['name'])
        
        if not pdb_file:
            print("    Structure prediction failed\n")
            history += f"Iter {iteration}: Structure prediction failed\n"
            continue
        
        # Validate
        structure_qc = validate_structure(pdb_file)
        
        print(f"   pLDDT: {structure_qc['pLDDT']:.2f}")
        
        if not structure_qc['passes_qc']:
            print(f"    REJECTED (pLDDT < {PLDDT_THRESHOLD})\n")
            history += f"Iter {iteration}: pLDDT {structure_qc['pLDDT']:.2f} - REJECTED\n"
            continue
        
        print(f" ACCEPTED\n")
        
        # Store candidate
        candidate_record = {
            **candidate,
            'pdb_file': pdb_file,
            'pLDDT': structure_qc['pLDDT'],
            'iteration': iteration
        }
        
        candidates.append(candidate_record)
        
        history += f"Iter {iteration}: ACCEPTED | pLDDT {structure_qc['pLDDT']:.2f} | dG {candidate['estimated_dG_kcal_mol']}\n"
        
        # Check if target reached
        if len(candidates) >= TARGET_CANDIDATES:
            print(f" Target of {TARGET_CANDIDATES} candidates reached!")
            break
        
        time.sleep(1)  # Rate limiting
    
    # Final report
    print("\n" + "="*70)
    print("DESIGN COMPLETE")
    print("="*70)
    
    if not candidates:
        print(" No candidates passed validation")
        return False
    
    print(f" {len(candidates)} candidates accepted\n")
    
    # Save results
    save_results(target_data, candidates)
    
    return True


# =====================================================
# RESULTS EXPORT
# =====================================================
def save_results(target_data: Dict, candidates: List[Dict]):
    """Save design results and generate reports."""
    
    os.makedirs("design_results", exist_ok=True)
    
    # Sort by pLDDT
    candidates_sorted = sorted(candidates, key=lambda x: x['pLDDT'], reverse=True)
    
    # Save JSON
    results = {
        'target': {
            'virus': target_data['virus_name'],
            'protein': target_data['target_protein'],
            'uniprot_id': target_data['uniprot_id'],
            'length': target_data['sequence_length']
        },
        'candidates': [
            {
                'name': c['name'],
                'sequence': c['sequence'],
                'length': c['length'],
                'pLDDT': c['pLDDT'],
                'estimated_dG': c['estimated_dG_kcal_mol'],
                'pdb_file': c['pdb_file'],
                'iteration': c['iteration']
            }
            for c in candidates_sorted
        ],
        'total_candidates': len(candidates)
    }
    
    with open("design_results/candidates.json", "w", encoding='utf-8') as f:
        json.dump(results, f, indent=2)
    
    # Generate human-readable report
    report = f"""
AEGIS DESIGN RESULTS
{'='*70}

TARGET
  Virus:     {target_data['virus_name']}
  Protein:   {target_data['target_protein']}
  UniProt:   {target_data['uniprot_id']}
  Length:    {target_data['sequence_length']} AA

SUMMARY
  Candidates Generated: {len(candidates)}
  Pass Rate: {len(candidates)} / {MAX_ITERATIONS} iterations

TOP CANDIDATES (sorted by pLDDT)
{'─'*70}
"""
    
    for i, c in enumerate(candidates_sorted, 1):
        report += f"""
#{i} - {c['name']}
  Sequence:     {c['sequence']}
  Length:       {c['length']} AA
  pLDDT:        {c['pLDDT']:.2f}
  Est. dG:      {c['estimated_dG_kcal_mol']:.2f} kcal/mol
  Structure:    {c['pdb_file']}
  Rationale:    {c['design_rationale'][:150]}...
"""
    
    report += f"\n{'='*70}\n"
    report += "NEXT STEPS:\n"
    report += "1. Visual inspection of structures (use PyMOL/ChimeraX)\n"
    report += "2. Molecular docking against target\n"
    report += "3. MD simulation for stability\n"
    report += "4. Experimental synthesis and testing\n"
    report += "="*70 + "\n"
    
    with open("design_results/report.txt", "w", encoding='utf-8') as f:
        f.write(report)
    
    print("Results saved:")
    print("   - design_results/candidates.json")
    print("   - design_results/report.txt")
    print(f"   - {len(candidates)} PDB files in structures/\n")
    
    # Print top 3
    print("TOP 3 CANDIDATES:")
    for i, c in enumerate(candidates_sorted[:3], 1):
        print(f"  {i}. {c['name']}: pLDDT {c['pLDDT']:.2f}")


# =====================================================
# ENTRY POINT
# =====================================================
if __name__ == "__main__":
    
    success = autonomous_design_loop()
    
    if success:
        print(" Design phase complete")
        sys.exit(0)
    else:
        print(" Design phase failed")
        sys.exit(1)
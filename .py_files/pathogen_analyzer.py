import os
import sys
import json
import re
import requests
from typing import Dict, Optional
from dotenv import load_dotenv
from Bio import SeqIO
from google import genai
from sympy import sequence

load_dotenv()

# =====================================================
# CONFIGURATION
# =====================================================
API_KEY = os.environ.get("GEMINI_API_KEY")
if not API_KEY:
    raise RuntimeError(" GEMINI_API_KEY not found in environment")

client = genai.Client(api_key=API_KEY)

# =====================================================
# UNIPROT INTEGRATION (GROUND TRUTH)
# =====================================================
def fetch_canonical_sequence(virus_name: str, protein_name: str) -> Optional[Dict]:
    """
    Query UniProt REST API for verified protein sequence.
    This prevents AI hallucinations.
    
    Returns:
        Dict with 'sequence', 'uniprot_id', 'length' or None if not found
    """
    print(f" Querying UniProt for: {virus_name} {protein_name}")
    
    # Construct search query
    query = f'"{virus_name}" AND protein_name:"{protein_name}"'
    url = "https://rest.uniprot.org/uniprotkb/search"
    
    params = {
        'query': query,
        'format': 'json',
        'size': 1  # Get top result
    }
    
    try:
        response = requests.get(url, params=params, timeout=15)
        
        if response.status_code != 200:
            print(f"     UniProt returned status {response.status_code}")
            return None
        
        data = response.json()
        
        if 'results' not in data or len(data['results']) == 0:
            print(f"     No UniProt entries found")
            return None
        
        entry = data['results'][0]
        
        # Extract sequence
        sequence = entry['sequence']['value']
        uniprot_id = entry['primaryAccession']
        length = entry['sequence']['length']
        organism = entry.get('organism', {}).get('scientificName', 'Unknown')
        
        print(f"    Found: {uniprot_id} | {length} AA | {organism}")
        
        return {
            'sequence': sequence,
            'uniprot_id': uniprot_id,
            'length': length,
            'organism': organism,
            'protein_name': entry.get('proteinDescription', {}).get('recommendedName', {})
                                .get('fullName', {}).get('value', protein_name)
        }
        
    except requests.exceptions.Timeout:
        print("    UniProt request timed out")
        return None
    except Exception as e:
        print(f"    UniProt query failed: {e}")
        return None


def try_alternative_search(virus_name: str) -> Optional[Dict]:
    """
    Fallback: Search by organism name only, return most relevant surface protein.
    """
    print(f" Trying alternative search for {virus_name}")
    
    # Common surface proteins for different virus families
    common_targets = [
        "spike glycoprotein",
        "envelope protein", 
        "glycoprotein",
        "surface protein",
        "hemagglutinin"
    ]
    
    for target in common_targets:
        result = fetch_canonical_sequence(virus_name, target)
        if result:
            print(f"    Found via alternative search: {target}")
            return result
    
    return None


# =====================================================
# SEQUENCE VALIDATION
# =====================================================
def validate_protein_sequence(sequence: str) -> bool:
    """
    Strict validation of amino acid sequence.
    """
    if not sequence or len(sequence) < 50:
        print(f"    Sequence too short: {len(sequence)} AA")
        return False
    
    if len(sequence) > 10000:
        print(f"     Unusually long sequence: {len(sequence)} AA")
    
    # Check for valid amino acids only
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    invalid_chars = set(sequence) - valid_aa
    
    if invalid_chars:
        print(f"    Invalid characters found: {invalid_chars}")
        return False
    
    # Check for suspicious patterns
    if "XXXX" in sequence or "NNNN" in sequence:
        print(f"    Placeholder characters detected")
        return False
    
    return True


# =====================================================
# AI-POWERED PATHOGEN IDENTIFICATION
# =====================================================
def identify_pathogen(fasta_header: str, genome_sample: str) -> Optional[Dict]:
    """
    Use AI to identify virus and target protein from FASTA metadata.
    AI is ONLY used for identification, NOT sequence generation.
    """
    
    prompt = f"""
        You are a viral genomics expert. Analyze this data and identify the pathogen.

        FASTA Header: {fasta_header}
        Genome Length: {len(genome_sample)} base pairs
        Genome Sample (first 500 chars): {genome_sample[:500]}

        TASK:
        1. Identify the virus scientific name (be specific: use full species name)
        2. Identify the primary therapeutic target protein (most important surface protein)
        3. Provide confidence level (high/medium/low)

        RULES:
        - Use EXACT scientific names (e.g., "Severe acute respiratory syndrome coronavirus 2", not "COVID-19")
        - Target should be a surface protein (Spike, Glycoprotein, Envelope, Hemagglutinin)
        - If ambiguous, state "low" confidence

        OUTPUT (strict JSON):
        {{
            "virus_name": "Full scientific name",
            "target_protein": "Specific protein name",
            "confidence": "high/medium/low",
            "reasoning": "Brief explanation of identification"
        }}
        """
    
    try:
        response = client.models.generate_content(
            model="gemini-2.0-flash",
            contents=prompt
        )
        
        # Extract JSON
        match = re.search(r"\{.*\}", response.text, re.DOTALL)
        if not match:
            print("    Failed to parse AI response")
            return None
        
        data = json.loads(match.group(0))
        
        # Validate response
        required_fields = ['virus_name', 'target_protein', 'confidence']
        if not all(field in data for field in required_fields):
            print("    Incomplete AI response")
            return None
        
        return data
        
    except Exception as e:
        print(f"    AI identification failed: {e}")
        return None


# =====================================================
# MAIN ANALYSIS PIPELINE
# =====================================================
def analyze_pathogen(fasta_file_path: str) -> bool:
    """
    Complete pathogen analysis pipeline with validation gates.
    
    Returns:
        True if successful, False otherwise
    """
    
    print("\n" + "="*70)
    print(" AEGIS PATHOGEN ANALYZER v2.0")
    print("="*70 + "\n")
    
    # ─────────────────────────────────────────────────────
    # STAGE 1: LOAD FASTA FILE
    # ─────────────────────────────────────────────────────
    if not os.path.exists(fasta_file_path):
        print(f" FATAL: File not found: {fasta_file_path}")
        return False
    
    print(f" Loading: {fasta_file_path}")
    
    try:
        records = list(SeqIO.parse(fasta_file_path, "fasta"))
        if not records:
            print(" FATAL: No sequences found in FASTA file")
            return False
        
        record = records[0]
        genome = str(record.seq)
        header = record.description
        
        print(f"   Loaded: {len(genome)} base pairs")
        
    except Exception as e:
        print(f" FATAL: Failed to parse FASTA: {e}")
        return False
    
    # ─────────────────────────────────────────────────────
    # STAGE 2: IDENTIFY PATHOGEN (AI)
    # ─────────────────────────────────────────────────────
    print("\n Stage 2: Pathogen Identification")
    
    identification = identify_pathogen(header, genome)
    
    if not identification:
        print(" FATAL: Could not identify pathogen")
        return False
    
    print(f"    Virus: {identification['virus_name']}")
    print(f"    Target: {identification['target_protein']}")
    print(f"    Confidence: {identification['confidence']}")
    
    if identification['confidence'] == 'low':
        print("     WARNING: Low confidence identification")
        user_confirm = input("   Continue anyway? (yes/no): ").strip().lower()
        if user_confirm != 'yes':
            print(" Analysis aborted by user")
            return False
    
    # ─────────────────────────────────────────────────────
    # STAGE 3: FETCH CANONICAL SEQUENCE (UNIPROT)
    # ─────────────────────────────────────────────────────
    print("\n Stage 3: Fetching Canonical Sequence from UniProt")
    
    uniprot_data = fetch_canonical_sequence(
        identification['virus_name'],
        identification['target_protein']
    )
    
    # Fallback to alternative search
    if not uniprot_data:
        print("   Primary search failed. Trying alternatives...")
        uniprot_data = try_alternative_search(identification['virus_name'])
    
    if not uniprot_data:
        print(" FATAL: Could not retrieve sequence from UniProt")
        print("   This virus/protein may not be in the database.")
        print("   Manual sequence entry required.")
        return False
    
    sequence = uniprot_data['sequence']
    
    # ─────────────────────────────────────────────────────
    # STAGE 4: VALIDATE SEQUENCE
    # ─────────────────────────────────────────────────────
    print("\n Stage 4: Sequence Validation")
    
    if not validate_protein_sequence(sequence):
        print(" FATAL: Sequence validation failed")
        return False
    
    print(f" Sequence validated: {len(sequence)} amino acids")
    
    # ─────────────────────────────────────────────────────
    # STAGE 5: SAVE RESULTS
    # ─────────────────────────────────────────────────────
    print("\n Stage 5: Saving Results")
    
    # Create output directory
    os.makedirs("analyzed_targets", exist_ok=True)
    
    # Save metadata
    metadata = {
        "virus_name": identification['virus_name'],
        "target_protein": uniprot_data['protein_name'],
        "uniprot_id": uniprot_data['uniprot_id'],
        "sequence_length": len(sequence),
        "organism": uniprot_data['organism'],
        "confidence": identification['confidence'],
        "source": "UniProt",
        "validated": True,
        "fasta_source": fasta_file_path
    }
    
    with open("analyzed_targets/target_metadata.json", "w", encoding='utf-8') as f:
        json.dump(metadata, f, indent=2)

    with open("analyzed_targets/target_sequence.txt", "w", encoding='utf-8') as f:
        f.write(sequence)
    
    # Save human-readable report
    report = f"""
        AEGIS PATHOGEN ANALYSIS REPORT
        {'='*70}

        IDENTIFICATION
        Virus:          {metadata['virus_name']}
        Target Protein: {metadata['target_protein']}
        UniProt ID:     {metadata['uniprot_id']}
        Organism:       {metadata['organism']}
        Confidence:     {metadata['confidence']}

        SEQUENCE
        Length:         {metadata['sequence_length']} amino acids
        Source:         UniProt (canonical sequence)
        Validated:      YES

        SEQUENCE DATA
        {sequence}

        {'='*70}
        Generated by AEGIS Pathogen Analyzer v2.0
        """
    
    with open("analyzed_targets/analysis_report.txt", "w", encoding='utf-8') as f:
        f.write(report)
    
    print("   Saved: analyzed_targets/target_metadata.json")
    print("   Saved: analyzed_targets/target_sequence.txt")
    print("   Saved: analyzed_targets/analysis_report.txt")
    
    # ─────────────────────────────────────────────────────
    # FINAL SUMMARY
    # ─────────────────────────────────────────────────────
    print("\n" + "="*70)
    print("ANALYSIS COMPLETE")
    print("="*70)
    print(f" Target: {metadata['virus_name']}")
    print(f" Protein: {metadata['target_protein']}")
    print(f" Sequence: {len(sequence)} AA (UniProt verified)")
    print(f" Status: READY FOR DESIGN PHASE")
    print("="*70 + "\n")
    
    return True


# =====================================================
# ENTRY POINT
# =====================================================
if __name__ == "__main__":
    
    if len(sys.argv) > 1:
        fasta_file = sys.argv[1]
    else:
        # Default test file
        fasta_file = "fasta_files/covid_sample.fasta"
    
    success = analyze_pathogen(fasta_file)
    
    if success:
        print(" Ready to proceed to designer module")
        sys.exit(0)
    else:
        print(" Analysis failed. Fix issues before proceeding.")
        sys.exit(1)
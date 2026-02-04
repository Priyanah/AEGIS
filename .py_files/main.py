import os
import sys
import subprocess

def run_command(command, description):
    """Run a command and handle errors."""
    print(f"\n{'='*70}")
    print(f" {description}")
    print(f"{'='*70}\n")
    
    result = subprocess.run(command, shell=True)
    
    if result.returncode != 0:
        print(f"\n {description} FAILED")
        print("Pipeline aborted.")
        sys.exit(1)
    
    print(f"\n {description} COMPLETE")
    return True


def main():
    """Run complete AEGIS pipeline."""
    
    if len(sys.argv) < 2:
        print("  No FASTA file provided. Using default...")
        fasta_file = "fasta_files/covid_sample.fasta"
        
        if not os.path.exists(fasta_file):
            print(f" Default file not found: {fasta_file}")
            print("Usage: python main.py <path_to_fasta_file>")
            print("Example: python main.py fasta_files/your_virus.fasta")
            sys.exit(1)
    else:
        fasta_file = sys.argv[1]
    
    print("\n" + "="*70)
    print("🧬 AEGIS AUTONOMOUS THERAPEUTIC DISCOVERY SYSTEM")
    print("="*70)
    print(f"\nInput: {fasta_file}\n")
    
    # Stage 1: Pathogen Analysis
    run_command(
        f"python .py_files/pathogen_analyzer.py {fasta_file}",
        "STAGE 1: Pathogen Analysis"
    )
    
    # Stage 2: Protein Design
    run_command(
        "python .py_files/designer_engine.py",
        "STAGE 2: Protein Design"
    )
    
    # Stage 3: Validation
    run_command(
        "python .py_files/validator.py",
        "STAGE 3: Validation"
    )
    
    print("\n" + "="*70)
    print(" AEGIS PIPELINE COMPLETE")
    print("="*70)
    print("\n Results:")
    print("   - analyzed_targets/")
    print("   - structures/")
    print("   - design_results/")
    print("\n Key files:")
    print("   - design_results/report.txt")
    print("   - design_results/validated_candidates.json")
    print("\n Next steps:")
    print("   1. Visual inspection (PyMOL/ChimeraX)")
    print("   2. Molecular docking")
    print("   3. Experimental validation")
    print("="*70 + "\n")


if __name__ == "__main__":
    main()
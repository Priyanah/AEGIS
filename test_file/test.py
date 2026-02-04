import os
import json
import sys

def test_dependencies():
    """Check all required packages."""
    print(" Testing Dependencies...")
    
    required = {
        'biopython': 'Bio',
        'requests': 'requests',
        'google-generativeai': 'google.generativeai'
    }
    
    missing = []
    
    for package, import_name in required.items():
        try:
            __import__(import_name)
            print(f"    {package}")
        except ImportError:
            print(f"    {package} MISSING")
            missing.append(package)
    
    if missing:
        print(f"\n Install missing packages:")
        print(f"   pip install {' '.join(missing)}")
        return False
    
    return True


def test_api_key():
    """Verify API key is configured."""
    print("\n Testing API Configuration...")
    
    from dotenv import load_dotenv
    load_dotenv()
    
    api_key = os.environ.get("GEMINI_API_KEY")
    
    if not api_key:
        print("    GEMINI_API_KEY not found in .env")
        return False
    
    if len(api_key) < 20:
        print("     API key seems too short")
        return False
    
    print("    API key configured")
    return True


def test_file_structure():
    """Check directory structure."""
    print("\n Testing Directory Structure...")
    
    required_dirs = ['fasta_files']
    
    for dir_name in required_dirs:
        if os.path.exists(dir_name):
            print(f"    {dir_name}/")
        else:
            print(f"     Creating {dir_name}/")
            os.makedirs(dir_name)
    
    return True


def test_esm_api():
    """Test ESMFold API connectivity."""
    print("\n Testing ESMFold API...")
    
    import requests
    
    test_sequence = "MKTAYIAKQRQISFVKSHFSRQLE"  # Short test peptide
    
    try:
        response = requests.post(
            "https://api.esmatlas.com/foldSequence/v1/pdb/",
            data=test_sequence,
            timeout=30
        )
        
        if response.status_code == 200 and "ATOM" in response.text:
            print("   ESMFold API accessible")
            return True
        else:
            print(f"   ESMFold returned status {response.status_code}")
            return False
            
    except Exception as e:
        print(f"    ESMFold API error: {e}")
        return False


def test_uniprot_api():
    """Test UniProt API connectivity."""
    print("\n Testing UniProt API...")
    
    import requests
    
    try:
        response = requests.get(
            "https://rest.uniprot.org/uniprotkb/search",
            params={'query': 'sars-cov-2 spike', 'size': 1, 'format': 'json'},
            timeout=10
        )
        
        if response.status_code == 200:
            data = response.json()
            if 'results' in data:
                print("    UniProt API accessible")
                return True
        
        print(f"    UniProt returned status {response.status_code}")
        return False
        
    except Exception as e:
        print(f"    UniProt API error: {e}")
        return False


def run_all_tests():
    """Run complete test suite."""
    
    print("\n" + "="*70)
    print(" AEGIS SYSTEM TEST SUITE")
    print("="*70 + "\n")
    
    tests = [
        ("Dependencies", test_dependencies),
        ("API Key", test_api_key),
        ("File Structure", test_file_structure),
        ("ESMFold API", test_esm_api),
        ("UniProt API", test_uniprot_api)
    ]
    
    results = []
    
    for name, test_func in tests:
        try:
            passed = test_func()
            results.append((name, passed))
        except Exception as e:
            print(f"   Test crashed: {e}")
            results.append((name, False))
    
    # Summary
    print("\n" + "="*70)
    print("TEST SUMMARY")
    print("="*70 + "\n")
    
    for name, passed in results:
        status = " PASS" if passed else " FAIL"
        print(f"   {status}: {name}")
    
    all_passed = all(passed for _, passed in results)
    
    print("\n" + "="*70)
    if all_passed:
        print(" ALL TESTS PASSED - System ready")
    else:
        print(" SOME TESTS FAILED - Fix issues before running")
    print("="*70 + "\n")
    
    return all_passed


if __name__ == "__main__":
    success = run_all_tests()
    sys.exit(0 if success else 1)
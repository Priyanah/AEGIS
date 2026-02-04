## 🛡️ PROJECT AEGIS
### Autonomous Epidemic Genomic Intelligence System
**From Virus to Binder Candidate in Minutes.**

---

## 📺 Project Demo
Watch demo vide: [https://vimeo.com/1159567855?share=copy&fl=sv&fe=ci](https://vimeo.com/1161757424?share=copy&fl=sv&fe=ci)
> *Go the link above to watch AEGIS design a Binder Candidate for the Zika Virus in real-time.*

The idea for AEGIS was born when I thought about the chaos of the COVID-19 pandemic. I watched as the world came to a standstill, waiting months for a vaccine while the virus spread unchecked


## 🚀 What it does
AEGIS is an autonomous computational discovery platform that compresses the earliest phase of therapeutic design—from months to minutes—by generating, filtering, structurally predicting, and docking candidate protein binders against viral targets.

Input: A raw genomic FASTA file (e.g., a newly sequenced pathogen genome) Output: Structurally validated protein binder blueprints with predicted 3D structures and molecular docking scores, ready for experimental synthesis and testing.


1. The Watchtower (Pathogen Analyzer):

* Ingests a raw genomic FASTA file
* Uses AI to identify the virus and its primary therapeutic target protein
* Fetches the verified canonical amino acid sequence from UniProt (not AI-generated—this eliminates hallucination)
* Validates the sequence for correctness before proceeding
* Zero human intervention required


2. The Architect (Designer Engine):

* Enters an autonomous Actor-Critic design loop
* Generates protein mini-binder candidates (50–80 amino acids)
* Each candidate is critiqued using biophysics-informed rules:
* Hydrophobic core ratio (must be 20–60%)
* Charge balance (positive vs negative residues)
* Forbidden patterns (polyglycine, polyproline, charge clusters)
* Amino acid validity
* Invalid designs are rejected before structure prediction—saving compute time
* Continues iterating until a configurable number of candidates pass all gates.


3. The Physics Engine (Structure Prediction + Validation):

* Each accepted design is sent to Meta AI's ESMFold for 3D atomic structure prediction
* The predicted structure is validated using:
* pLDDT confidence score (extracted from the PDB B-factor column)—must exceed 70.0 to pass
* Radius of gyration—measures compactness
* Candidates with low-confidence structures are rejected automatically
* All passing structures are saved as PDB files


4. Molecular Docking (HDOCK):

* The top candidate structure is docked against the experimentally determined target protein structure (downloaded from RCSB PDB)
* HDOCK predicts how the designed binder physically binds to the target, producing:
* A docking score (binding strength estimate)
* A confidence score (reliability of prediction)
* Top 10 binding poses (different ways it could bind)
* Results are visualized as a docked complex



## 🛠️ How I built it
-> Core Technologies

* Python—Pipeline orchestration, validation logic, agent coordination
* Google Gemini 2.0 Flash API—Fast iterative reasoning and design generation
* BioPython—FAST A parsing and sequence handling
* UniProt REST API—Ground-truth protein sequence retrieval (eliminates hallucination)
* Meta AI ESMFold—3D protein structure prediction
* HDOCK—Protein-protein docking and binding prediction
* PyMOL—3D structure visualization and validation
* Agentic Design Logic Rather than asking an LLM for a single "best" answer, AEGIS enforces a self-critical reasoning loop:

-> Generate a candidate sequence
* Validate it against physics-based rules (length, composition, forbidden patterns)
* Predict its 3D structure using ESMFold
* Check structure confidence (pLDDT)
* If it fails at any step, log the failure reason and iterate
* Only candidates passing ALL gates are accepted
* This prevents hallucinated or meaningless outputs from entering the pipeline.


## 🏆 Accomplishments
Test Target: SARS-CoV-2 Spike Glycoprotein

Genome: 29,903 base pairs (full SARS-CoV-2 genome) Target protein: Spike glycoprotein (1,273 amino acids) Source: UniProt ID A0A6B9XJC0 (verified, not AI-generated)

Design Results: The top-ranked model, Model_1, achieved the strongest binding with a docking score of –219.27 and the highest confidence score (0.7999), making it the most promising candidate despite a relatively high ligand RMSD of 348.71 Å. Model_2 and Model_3 followed with docking scores of –214.19 and –208.79, paired with solid confidence scores of 0.7831 and 0.7642. As the ranking progresses, docking scores become less negative (down to –187.36 for Model_10), and confidence scores gradually decrease from 0.7999 to 0.6786. Ligand RMSD values varied widely across models, ranging from ~311 Å to over 400 Å, reflecting differences in structural alignment. Overall, the analysis highlights Model_1 as the best candidate, with Models_2 and 3 also showing strong binding potential, while lower-ranked models exhibit weaker interactions.


## 💭 Final Thought
" AEGIS is not a cure generator. It is a decision-compression engine. AEGIS does not replace scientists. It amplifies them. "

By shrinking the time between genome sequencing and scientifically credible, structurally validated hypotheses, AEGIS allows biology to begin sooner — when time matters most. The future of medicine is not AI replacing scientists. It is AI amplifying them.


## 👇Here are some images:


<img width="806" height="434" alt="image" src="https://github.com/user-attachments/assets/c20bba3b-cf2e-4eac-b9ec-201098697f1f" />



* PyMol Software used for testing and visualizing AEGIS_V007 vs CoV-2 Spike protein
<img width="806" height="434" alt="image" src="https://github.com/user-attachments/assets/709459b0-92c5-40cb-a5a9-2f8740779bc5" />



* HDOCK analysis
<img width="505" height="573" alt="image" src="https://github.com/user-attachments/assets/79330e5f-dd21-4169-8660-e11fafc1b2c2" />



* Docking Analysis Table
<img width="806" height="153" alt="image" src="https://github.com/user-attachments/assets/35ac0ce4-d733-49bc-ae76-8bf538e45790" />


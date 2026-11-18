
# PhyloScope
### From DNA Sequences to Explainable Evolutionary Insights

PhyloScope is a bioinformatics web application designed to analyze DNA sequences, perform multiple sequence alignment, construct phylogenetic trees, and provide explainable insights into evolutionary relationships.

The platform integrates sequence quality assessment, alignment, phylogenetic tree construction, topology comparison, and automated reporting into a unified workflow.

---

## Key Features

### 1. DNA Sequence Quality Assessment
- Validate uploaded DNA sequences.
- Detect invalid and ambiguous nucleotide bases.
- Identify duplicate sequences and identifiers.
- Check sequence length differences.
- Report potential sequence quality issues.

### 2. Multiple Sequence Alignment
- Perform Multiple Sequence Alignment (MSA) using MAFFT.
- Generate aligned DNA sequences.
- Calculate alignment coverage.
- Preview and download aligned sequences.

### 3. Phylogenetic Tree Construction
Supports two tree construction approaches:

- **Neighbor-Joining (NJ):** Distance-based phylogenetic tree construction.
- **Maximum Likelihood (ML):** Model-based phylogenetic tree construction using IQ-TREE.

IQ-TREE ModelFinder can automatically select an appropriate evolutionary model.

### 4. Phylogenetic Tree Visualization
- Interactive phylogenetic tree visualization.
- Display evolutionary relationships between sequences.
- View and download Newick tree files.

### 5. Tree Topology Comparison
- Compare Neighbor-Joining and Maximum Likelihood trees.
- Identify shared and different evolutionary splits.
- Calculate Robinson-Foulds (RF) distance.
- Calculate normalized topology similarity.

### 6. Explainable Evolutionary Insights
- Generate rule-based interpretations of analysis results.
- Highlight sequence quality and alignment issues.
- Explain tree comparison results.
- Present statistical support information where available.

### 7. Automated PDF Reports
- Generate downloadable analysis reports.
- Include sequence quality results.
- Include alignment statistics.
- Summarize phylogenetic analysis and interpretations.

---

## Technology Stack

| Category | Technologies |
|---|---|
| Programming Language | Python |
| Backend Framework | Flask |
| Frontend | HTML, CSS, JavaScript |
| Sequence Processing | Biopython |
| Multiple Sequence Alignment | MAFFT |
| Phylogenetic Analysis | IQ-TREE 3 |
| Data Processing | Pandas, NumPy |
| Visualization | Plotly, Matplotlib |
| Scientific Computing | SciPy |
| Tree Processing | DendroPy |
| PDF Generation | ReportLab |

---

## Project Structure

```text
PhyloScope/
│
├── app.py
├── requirements.txt
├── README.md
│
├── templates/
│   ├── base.html
│   ├── index.html
│   ├── results.html
│   └── history.html
│
├── static/
│   ├── css/
│   │   └── style.css
│   └── images/
│
├── uploads/
│
└── results/
```

---

## Installation and Setup

### Prerequisites

Install the following software:

- Python 3.11 or later
- Visual Studio Code
- MAFFT
- IQ-TREE 3
- Git (optional)

### Step 1: Clone the Repository

```bash
git clone https://github.com/NiteshDhage/Phylogenetic-Tree-Construction
cd PhyloScope
```

If you already have the project locally, open its folder in VS Code.

### Step 2: Create a Virtual Environment

```bash
python -m venv venv
```

Activate it on Windows PowerShell:

```powershell
.\venv\Scripts\Activate.ps1
```

### Step 3: Install Python Dependencies

```bash
python -m pip install -r requirements.txt
```

### Step 4: Verify External Tools

Check MAFFT:

```powershell
mafft.bat --version
```

Check IQ-TREE:

```powershell
iqtree3 --version
```

Make sure both programs are accessible through your system PATH.

### Step 5: Configure Environment Variables

Create a `.env` file in the project root if NCBI Entrez integration is enabled.

```env
NCBI_EMAIL=your_email@example.com
FLASK_SECRET_KEY=replace_with_a_secure_random_key
```

Do not commit `.env` to Git.

### Step 6: Run the Application

```bash
python app.py
```

Open the application in your browser:

```text
http://127.0.0.1:5000
```

---

## How to Use PhyloScope

1. Open the PhyloScope web application.
2. Upload a DNA FASTA file or provide NCBI accession numbers.
3. Configure the sequence analysis settings.
4. Run sequence quality assessment.
5. Perform multiple sequence alignment using MAFFT.
6. Construct phylogenetic trees using NJ, ML, or both.
7. Explore interactive tree visualizations.
8. Compare tree topologies when both methods are selected.
9. Review explainable evolutionary insights.
10. Download the analysis report as a PDF.

---

## Input Format

PhyloScope accepts DNA sequences in FASTA format.

Example:

```fasta
>Species_1
ATGCTAGCTAGCTACGATCGATCGATCGTAGCTAGCTAGCATCGATCG

>Species_2
ATGCTAGCTAGCTACGATCGATCGATCGTAGCTAGCTAGCATCGATCA

>Species_3
ATGCTAGCTAGCTACGATCGATCGATCGTAGCTAGCTAGCATCAATCA

>Species_4
ATGCTAGCTAGCTACGATCGATCGATCGTAGCTAGCTAGCATCAATGA

>Species_5
ATGCTAGCTAGCTACGATCGATCGATCGTAGCTAGCTAGTATCAATGA

>Species_6
ATGCTAGCTAGCTACGATCGATCGATCGTAGCTAGCTAGTATCAATGT

```

---

## Scientific Considerations

- Sequence quality and alignment quality influence phylogenetic results.
- Neighbor-Joining and Maximum Likelihood use different analytical approaches.
- Bootstrap support measures support for inferred branches; it is not the same as overall tree accuracy.
- Tree topology similarity does not represent statistical confidence.
- A phylogenetic tree inferred from a single gene represents a gene tree and may not fully represent the evolutionary history of species.

---

## Future Enhancements

- Advanced sequence quality diagnostics.
- Branch-level evolutionary explanations.
- Additional phylogenetic reconstruction methods.
- Enhanced tree comparison metrics.
- Expanded report customization.
- Improved analysis history and reproducibility.

---

## Project Objective

The objective of PhyloScope is to make phylogenetic analysis more accessible, transparent, and interpretable by combining established bioinformatics tools with an integrated and explainable analysis workflow.

---

## License

This project is currently developed for educational and research purposes.

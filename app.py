from flask import Flask, render_template
from flask import render_template, request, redirect, url_for, flash
from werkzeug.utils import secure_filename
from pathlib import Path
from flask import session, abort
from pathlib import Path
import json
from datetime import datetime
import os
import json
import secrets
import shutil
import subprocess
from io import StringIO
from Bio import Phylo
import plotly.graph_objects as go
import plotly.io as pio
from pathlib import Path
from datetime import datetime, timezone

from flask import (
    Flask, render_template, request, redirect,
    url_for, flash, abort, send_file
)

from werkzeug.utils import secure_filename

from Bio import SeqIO, Entrez, Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceTreeConstructor
)
BASE_DIR = Path(__file__).resolve().parent

RESULTS_FOLDER = BASE_DIR / "results"
UPLOAD_FOLDER = BASE_DIR / "uploads"

RESULTS_FOLDER.mkdir(exist_ok=True)
UPLOAD_FOLDER.mkdir(exist_ok=True)

app = Flask(__name__)
app.secret_key = os.environ.get(
    "FLASK_SECRET_KEY",
    "change-this-development-key"
)

MAFFT_PATH = shutil.which("mafft")
IQTREE_PATH = shutil.which("iqtree3")




def generate_evolutionary_interpretations(result):
    """
    Generate evidence-based, rule-driven interpretations.
    """

    interpretations = []

    qc = result.get("qc", {})
    comparison = result.get("comparison")
    coverage = result.get("alignment_coverage")

    # 1. Sequence quality
    valid = qc.get("valid_sequences", 0)
    invalid = qc.get("invalid_sequences", 0)
    duplicates = qc.get("duplicate_sequences", 0)
    ambiguous = qc.get("ambiguous_bases", 0)

    if valid >= 2 and invalid == 0:
        interpretations.append(
            f"All {valid} retained sequences passed the "
            "sequence validation checks. They were eligible "
            "for downstream phylogenetic analysis."
        )

    elif invalid > 0:
        interpretations.append(
            f"{invalid} sequence record(s) failed validation. "
            "Interpret the resulting trees with caution because "
            "some input records were excluded."
        )

    if duplicates > 0:
        interpretations.append(
            f"{duplicates} duplicate sequence record(s) were "
            "detected. Identical DNA sequences do not provide "
            "independent evolutionary information."
        )

    if ambiguous > 0:
        interpretations.append(
            f"The input contains {ambiguous} ambiguous nucleotide "
            "position(s). These may reduce the information available "
            "for resolving evolutionary relationships."
        )

    # 2. Alignment coverage
    if isinstance(coverage, (int, float)):
        if coverage >= 95:
            interpretations.append(
                f"Alignment coverage is {coverage:.2f}%. "
                "A high proportion of alignment positions contain "
                "nucleotides rather than gaps."
            )

        elif coverage >= 80:
            interpretations.append(
                f"Alignment coverage is {coverage:.2f}%. "
                "Some alignment positions contain gaps, so inspect "
                "the alignment before interpreting the trees."
            )

        else:
            interpretations.append(
                f"Alignment coverage is {coverage:.2f}%, indicating "
                "substantial gaps or missing positions. Review "
                "sequence completeness and alignment quality."
            )

    # 3. NJ and ML topology comparison
    if comparison:
        rf = comparison.get("rf_distance")
        similarity = comparison.get("similarity")

        if rf == 0:
            interpretations.append(
                "The Neighbor-Joining and Maximum Likelihood "
                "trees have identical unrooted topologies. "
                "Both methods recovered the same branching "
                "relationships for the analyzed taxa."
            )

        elif isinstance(similarity, (int, float)):
            interpretations.append(
                f"The NJ and ML trees show {similarity:.2f}% "
                "normalized split agreement. Their differing "
                "splits indicate that some branching relationships "
                "depend on the reconstruction method."
            )

    elif result.get("tree_method") in ("nj", "ml"):
        interpretations.append(
            "Only one tree-building method was selected. "
            "A cross-method topology comparison could not be performed."
        )

    # 4. Bootstrap support
    ml_tree = None

    try:
        ml_tree = load_tree_from_result(result, "ml")
    except (ValueError, FileNotFoundError, OSError):
        pass

    if ml_tree is not None:
        supports = [
            clade.confidence
            for clade in ml_tree.find_clades()
            if not clade.is_terminal()
            and clade.confidence is not None
        ]

        if supports:
            mean_support = sum(supports) / len(supports)

            interpretations.append(
                f"The ML tree contains {len(supports)} internal "
                f"branch support value(s), with a mean support "
                f"of {mean_support:.1f}. Individual branches should "
                "be examined because average support can conceal "
                "weakly supported relationships."
            )

        else:
            interpretations.append(
                "No internal branch support values were available "
                "in the ML tree. Branching relationships should "
                "not be interpreted as statistically supported "
                "without additional support analysis."
            )

    # 5. Scientific limitation
    interpretations.append(
        "These trees represent gene-level evolutionary "
        "relationships inferred from the analyzed sequence data. "
        "They should not automatically be interpreted as definitive "
        "species trees."
    )

    return interpretations



def get_analysis_directory(analysis_id):
    """Return the directory belonging to one analysis."""
    if not analysis_id.isalnum():
        raise ValueError("Invalid analysis ID.")

    analysis_dir = (RESULTS_FOLDER / analysis_id).resolve()
    results_root = RESULTS_FOLDER.resolve()

    if analysis_dir.parent != results_root:
        raise ValueError("Invalid analysis directory.")

    return analysis_dir


def load_tree_from_result(result, method):
    """
    Load an NJ or ML tree from saved Newick text or a file.
    """
    method = method.lower()

    if method not in ("nj", "ml"):
        raise ValueError("Unsupported tree method.")

    analysis_id = str(result.get("analysis_id", ""))
    analysis_dir = get_analysis_directory(analysis_id)

    # First try Newick text stored in the JSON metadata.
    newick_text = result.get(f"{method}_newick")

    if isinstance(newick_text, str) and newick_text.strip():
        return Phylo.read(
            StringIO(newick_text.strip()),
            "newick"
        )

    # Then try the path stored in the JSON metadata.
    stored_path = result.get(f"{method}_tree_path")

    if stored_path:
        candidate = Path(stored_path)

        if not candidate.is_absolute():
            candidate = analysis_dir / candidate

        candidate = candidate.resolve()

        # Prevent paths from escaping this analysis directory.
        if candidate.is_relative_to(analysis_dir) and candidate.is_file():
            return Phylo.read(str(candidate), "newick")

    # Search common output filenames.
    if method == "nj":
        filenames = [
            "nj_tree.newick",
            "nj_tree.nwk",
            "nj_tree.treefile",
            "nj.newick",
            "nj.nwk",
        ]
    else:
        filenames = [
            "ml_tree.treefile",
            "ml_tree.newick",
            "ml_tree.nwk",
            "iqtree.treefile",
        ]

    for filename in filenames:
        candidate = analysis_dir / filename

        if candidate.is_file():
            return Phylo.read(str(candidate), "newick")

    raise FileNotFoundError(
        f"{method.upper()} Newick tree was not found "
        f"in {analysis_dir}. Check the tree output filename."
    )


def create_tree_plot(tree, title):
    """Create an interactive rectangular phylogenetic tree."""

    terminals = tree.get_terminals()

    if not terminals:
        raise ValueError("The tree contains no terminal sequences.")

    # Calculate horizontal branch positions.
    depths = tree.depths()

    if not depths or max(depths.values()) == 0:
        depths = tree.depths(unit_branch_lengths=True)

    # Give each terminal a vertical position.
    y_positions = {
        id(terminal): index
        for index, terminal in enumerate(terminals)
    }

    def calculate_y(clade):
        clade_id = id(clade)

        if clade_id in y_positions:
            return y_positions[clade_id]

        child_positions = [
            calculate_y(child) for child in clade.clades
        ]

        y_positions[clade_id] = (
            sum(child_positions) / len(child_positions)
        )

        return y_positions[clade_id]

    calculate_y(tree.root)

    x_values = []
    y_values = []

    # Draw vertical and horizontal branch segments.
    for clade in tree.find_clades(order="preorder"):

        if not clade.clades:
            continue

        parent_x = depths[clade]

        child_y = [
            y_positions[id(child)]
            for child in clade.clades
        ]

        parent_y = y_positions[id(clade)]

        x_values.extend([
            parent_x, parent_x, None
        ])

        y_values.extend([
            min(child_y), max(child_y), None
        ])

        for child in clade.clades:
            x_values.extend([
                parent_x, depths[child], None
            ])

            y_values.extend([
                y_positions[id(child)],
                y_positions[id(child)],
                None
            ])

    figure = go.Figure()

    figure.add_trace(
        go.Scatter(
            x=x_values,
            y=y_values,
            mode="lines",
            line=dict(width=1.6),
            hoverinfo="skip",
            name="Branches"
        )
    )

    # Add terminal labels and hover information.
    figure.add_trace(
        go.Scatter(
            x=[depths[t] for t in terminals],
            y=[y_positions[id(t)] for t in terminals],
            mode="markers+text",
            text=[
                t.name or "Unnamed sequence"
                for t in terminals
            ],
            textposition="middle right",
            marker=dict(size=7),
            hovertemplate=(
                "Sequence: %{text}<br>"
                "Distance from root: %{x:.5f}"
                "<extra></extra>"
            ),
            name="Taxa"
        )
    )

    figure.update_layout(
        title=title,
        height=max(420, len(terminals) * 32),
        margin=dict(l=35, r=190, t=65, b=45),
        template="plotly_white",
        hovermode="closest",
        xaxis_title="Cumulative branch length",
        yaxis=dict(
            showticklabels=False,
            showgrid=False,
            zeroline=False,
            autorange="reversed"
        ),
        xaxis=dict(
            showgrid=True,
            zeroline=False
        ),
        showlegend=False
    )

    return pio.to_html(
        figure,
        full_html=False,
        include_plotlyjs=True,
        config={
            "responsive": True,
            "scrollZoom": True,
            "displayModeBar": True
        }
    )


def get_unrooted_splits(tree):
    """Extract non-trivial unrooted bipartitions."""

    taxa = {
        terminal.name
        for terminal in tree.get_terminals()
    }

    if len(taxa) < 4:
        return set()

    splits = set()

    for clade in tree.find_clades(order="preorder"):

        if clade == tree.root or clade.is_terminal():
            continue

        side_a = {
            terminal.name
            for terminal in clade.get_terminals()
        }

        side_b = taxa - side_a

        if len(side_a) < 2 or len(side_b) < 2:
            continue

        a = tuple(sorted(side_a))
        b = tuple(sorted(side_b))

        if len(a) < len(b):
            split = a
        elif len(b) < len(a):
            split = b
        else:
            split = min(a, b)

        splits.add(split)

    return splits


def compare_phylogenetic_trees(nj_tree, ml_tree):
    """Compare unrooted tree topologies using RF distance."""

    nj_taxa = {
        terminal.name for terminal in nj_tree.get_terminals()
    }

    ml_taxa = {
        terminal.name for terminal in ml_tree.get_terminals()
    }

    if nj_taxa != ml_taxa:
        raise ValueError(
            "NJ and ML trees contain different sequence names. "
            "Tree comparison requires identical taxa."
        )

    nj_splits = get_unrooted_splits(nj_tree)
    ml_splits = get_unrooted_splits(ml_tree)

    shared = nj_splits & ml_splits
    different = nj_splits ^ ml_splits

    rf_distance = len(different)
    total_splits = len(nj_splits) + len(ml_splits)

    similarity = (
        100.0
        if total_splits == 0
        else 100.0 * (1 - rf_distance / total_splits)
    )

    return {
        "taxa_count": len(nj_taxa),
        "nj_splits": len(nj_splits),
        "ml_splits": len(ml_splits),
        "shared_splits": len(shared),
        "different_splits": len(different),
        "rf_distance": rf_distance,
        "similarity": round(similarity, 2),
        "summary": (
            "Both methods produced identical unrooted "
            "topologies."
            if rf_distance == 0
            else
            "The methods produced different unrooted "
            "topologies."
        )
    }


def prepare_tree_results(result):
    """Generate tree plots and comparison independently."""

    result["nj_plot"] = None
    result["ml_plot"] = None
    result["comparison"] = None
    result["tree_errors"] = []

    method = str(
        result.get("tree_method", "both")
    ).lower().strip()

    nj_tree = None
    ml_tree = None

    if method in ("nj", "both"):
        try:
            nj_tree = load_tree_from_result(result, "nj")

            result["nj_newick"] = nj_tree.format("newick")

            result["nj_plot"] = create_tree_plot(
                nj_tree,
                "Neighbor-Joining Phylogenetic Tree"
            )

        except Exception as error:
            result["tree_errors"].append(
                f"NJ tree: {error}"
            )

    if method in ("ml", "both"):
        try:
            ml_tree = load_tree_from_result(result, "ml")

            result["ml_newick"] = ml_tree.format("newick")

            result["ml_plot"] = create_tree_plot(
                ml_tree,
                "Maximum Likelihood Phylogenetic Tree"
            )

        except Exception as error:
            result["tree_errors"].append(
                f"ML tree: {error}"
            )

    if nj_tree is not None and ml_tree is not None:
        try:
            result["comparison"] = compare_phylogenetic_trees(
                nj_tree,
                ml_tree
            )

        except Exception as error:
            result["tree_errors"].append(
                f"Tree comparison: {error}"
            )

    return result






@app.route("/")
def index():
    return render_template("index.html")


def fetch_ncbi_sequences(accessions):
    """Download FASTA records from NCBI."""

    email = os.environ.get("NCBI_EMAIL")

    if not email:
        raise RuntimeError(
            "Set the NCBI_EMAIL environment variable before "
            "using NCBI accession retrieval."
        )

    Entrez.email = email

    with Entrez.efetch(
        db="nuccore",
        id=accessions,
        rettype="fasta",
        retmode="text"
    ) as handle:
        records = list(SeqIO.parse(handle, "fasta"))

    if not records:
        raise ValueError("NCBI returned no sequences.")

    return records



def load_fasta_sequences(fasta_path):
    records = list(
        SeqIO.parse(str(fasta_path), "fasta-blast")
    )

    if not records:
        raise ValueError("No sequences found in FASTA file.")

    name_counts = {}
    renamed_records = []

    for record in records:
        original_name = record.id

        count = name_counts.get(original_name, 0) + 1
        name_counts[original_name] = count

        if count == 1:
            new_name = original_name
        else:
            new_name = f"{original_name}_{count}"

        record.id = new_name
        record.name = new_name
        record.description = new_name

        renamed_records.append(record)

    return renamed_records

def validate_sequences(records):
    """Perform basic DNA sequence quality checks."""

    valid_dna = set("ACGTRYSWKMBDHVN")
    valid_records = []
    invalid_records = []
    duplicate_names = []
    seen_sequences = set()
    ambiguous_count = 0

    for record in records:

        sequence = str(record.seq).upper().replace("U", "T")
        sequence = "".join(sequence.split())

        if not sequence:
            invalid_records.append(record.id)
            continue

        if not set(sequence).issubset(valid_dna):
            invalid_records.append(record.id)
            continue

        if sequence in seen_sequences:
            duplicate_names.append(record.id)
            continue

        seen_sequences.add(sequence)

        ambiguous_count += sum(
            base not in {"A", "C", "G", "T"}
            for base in sequence
        )

        valid_records.append(
            SeqRecord(
                Seq(sequence),
                id=record.id,
                description=""
            )
        )

    if invalid_records:
        raise ValueError(
            "Invalid DNA sequences detected: "
            + ", ".join(invalid_records)
        )

    if len(valid_records) < 2:
        raise ValueError(
            "At least two unique valid DNA sequences are required."
        )

    lengths = [len(record.seq) for record in valid_records]

    qc = {
        "valid_sequences": len(valid_records),
        "invalid_sequences": len(invalid_records),
        "duplicate_sequences": len(duplicate_names),
        "duplicate_names": duplicate_names,
        "ambiguous_bases": ambiguous_count,
        "minimum_length": min(lengths),
        "maximum_length": max(lengths),
        "summary": (
            "Sequence validation completed successfully."
        ),
        "warnings": []
    }

    if duplicate_names:
        qc["warnings"].append(
            "Duplicate sequences were excluded: "
            + ", ".join(duplicate_names)
        )

    if ambiguous_count:
        qc["warnings"].append(
            "Ambiguous DNA bases were detected."
        )

    if min(lengths) != max(lengths):
        qc["warnings"].append(
            "Input sequences have different lengths."
        )

    return valid_records, qc


def save_fasta(records, output_path):
    """Write records to FASTA format."""

    SeqIO.write(records, str(output_path), "fasta")


def run_mafft(input_path, output_path):
    """Run MAFFT and save the multiple sequence alignment."""

    if not MAFFT_PATH:
        raise RuntimeError(
            "MAFFT was not found. Check your installation and PATH."
        )

    command = [
        MAFFT_PATH,
        "--auto",
        str(input_path)
    ]

    with open(output_path, "w", encoding="utf-8") as output_file:

        process = subprocess.run(
            command,
            stdout=output_file,
            stderr=subprocess.PIPE,
            text=True,
            timeout=1800
        )

    if process.returncode != 0:
        raise RuntimeError(
            "MAFFT failed: " + process.stderr[-2000:]
        )

    alignment = list(SeqIO.parse(str(output_path), "fasta"))

    if len(alignment) < 2:
        raise RuntimeError(
            "MAFFT did not produce a valid alignment."
        )

    lengths = {len(record.seq) for record in alignment}

    if len(lengths) != 1:
        raise RuntimeError(
            "MAFFT output has inconsistent alignment lengths."
        )

    return alignment


def build_neighbor_joining_tree(alignment, output_path):
    """Construct a Neighbor-Joining tree from aligned sequences."""

    multiple_alignment = MultipleSeqAlignment(alignment)

    calculator = DistanceCalculator("identity")
    distance_matrix = calculator.get_distance(multiple_alignment)

    constructor = DistanceTreeConstructor()
    tree = constructor.nj(distance_matrix)

    Phylo.write(tree, str(output_path), "newick")

    return tree


def build_maximum_likelihood_tree(
    alignment_path,
    output_prefix,
    bootstrap
):
    """Run IQ-TREE 2 Maximum Likelihood analysis."""

    if not IQTREE_PATH:
        raise RuntimeError(
            "IQ-TREE was not found. Check your installation and PATH."
        )

    command = [
        IQTREE_PATH,
        "-s", str(alignment_path),
        "-m", "MFP",
        "-B", str(bootstrap),
        "-nt", "AUTO",
        "-pre", str(output_prefix)
    ]

    process = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=3600
    )

    if process.returncode != 0:
        raise RuntimeError(
            "IQ-TREE failed: "
            + process.stderr[-2000:]
            + process.stdout[-2000:]
        )

    tree_path = Path(str(output_prefix) + ".treefile")

    if not tree_path.exists():
        raise RuntimeError(
            "IQ-TREE completed without producing a tree file."
        )

    return tree_path


def calculate_alignment_coverage(alignment):
    """Calculate the mean non-gap proportion across sequences."""

    total_positions = 0
    non_gap_positions = 0

    for record in alignment:
        sequence = str(record.seq)
        total_positions += len(sequence)
        non_gap_positions += sum(
            base not in {"-", "."}
            for base in sequence
        )

    if total_positions == 0:
        return 0

    return round(
        100 * non_gap_positions / total_positions,
        2
    )


def save_analysis_result(result, analysis_id):
    """Save analysis metadata as JSON."""

    result_path = RESULTS_FOLDER / f"{analysis_id}.json"

    with open(result_path, "w", encoding="utf-8") as file:
        json.dump(result, file, indent=4)

    return result_path



@app.route("/analyze", methods=["POST"])
def analyze():

    input_method = request.form.get("input_method")
    sequence_type = request.form.get("sequence_type", "DNA")
    tree_method = request.form.get("tree_method", "both")
    bootstrap = request.form.get("bootstrap", "500")

    if sequence_type.upper() != "DNA":
        flash("This pipeline currently supports DNA sequences only.", "error")
        return redirect(url_for("index"))

    if tree_method not in {"nj", "ml", "both"}:
        flash("Invalid tree construction method.", "error")
        return redirect(url_for("index"))

    if bootstrap not in {"100", "500", "1000"}:
        flash("Invalid bootstrap configuration.", "error")
        return redirect(url_for("index"))

    analysis_id = secrets.token_hex(6)
    analysis_folder = RESULTS_FOLDER / analysis_id
    analysis_folder.mkdir(parents=True, exist_ok=False)

    try:

        # 1. Obtain input sequences
        if input_method == "upload":

            uploaded_file = request.files.get("fasta_file")

            if not uploaded_file or not uploaded_file.filename:
                raise ValueError("Please upload a FASTA file.")

            filename = secure_filename(uploaded_file.filename)

            allowed_extensions = {
                ".fasta", ".fa", ".fas", ".fna", ".txt"
            }

            if Path(filename).suffix.lower() not in allowed_extensions:
                raise ValueError("Unsupported FASTA file format.")

            input_path = analysis_folder / "input.fasta"
            uploaded_file.save(input_path)

            records = load_fasta_sequences(input_path)

        elif input_method == "ncbi":

            raw_accessions = request.form.get("accessions", "")

            accessions = [
                item.strip()
                for item in raw_accessions.replace(",", "\n").splitlines()
                if item.strip()
            ]

            if len(accessions) < 2:
                raise ValueError(
                    "Enter at least two NCBI accession IDs."
                )

            records = fetch_ncbi_sequences(accessions)

            input_path = analysis_folder / "input.fasta"
            save_fasta(records, input_path)

        else:
            raise ValueError("Invalid input method.")

        # 2. Sequence quality control
        valid_records, qc = validate_sequences(records)

        validated_path = analysis_folder / "validated.fasta"
        save_fasta(valid_records, validated_path)

        # 3. Multiple sequence alignment using MAFFT
        alignment_path = analysis_folder / "aligned.fasta"

        alignment = run_mafft(
            validated_path,
            alignment_path
        )

        alignment_length = len(alignment[0].seq)

        coverage = calculate_alignment_coverage(alignment)

        # 4. Initialize result metadata
        result = {
            "analysis_id": analysis_id,
            "created_at": datetime.now(timezone.utc).isoformat(),
            "sequence_type": "DNA",
            "alignment_tool": "MAFFT",
            "tree_method": tree_method.upper(),
            "bootstrap": int(bootstrap),
            "total_sequences": len(alignment),
            "alignment_length": alignment_length,
            "alignment_coverage": coverage,
            "qc": qc,
            "quality_status": (
                "Passed with warnings"
                if qc["warnings"]
                else "Passed"
            ),
            "alignment_available": True,
            "alignment_file": str(alignment_path.relative_to(BASE_DIR)),
            "report_available": False,
            "trees_generated": [],
            "nj_newick": None,
            "ml_newick": None,
            "comparison": {
                "summary": "Tree comparison has not yet been implemented."
            },
            "interpretations": []
        }

        # 5. Neighbor-Joining tree
        if tree_method in {"nj", "both"}:

            nj_path = analysis_folder / "nj_tree.nwk"

            nj_tree = build_neighbor_joining_tree(
                alignment,
                nj_path
            )

            result["nj_newick"] = nj_tree.format("newick")
            result["nj_tree_file"] = str(
                nj_path.relative_to(BASE_DIR)
            )
            result["trees_generated"].append("Neighbor Joining")

        # 6. Maximum Likelihood tree
        if tree_method in {"ml", "both"}:

            ml_prefix = analysis_folder / "ml_analysis"

            ml_tree_path = build_maximum_likelihood_tree(
                alignment_path,
                ml_prefix,
                int(bootstrap)
            )

            ml_tree = Phylo.read(str(ml_tree_path), "newick")

            result["ml_newick"] = ml_tree.format("newick")
            result["ml_tree_file"] = str(
                ml_tree_path.relative_to(BASE_DIR)
            )
            result["trees_generated"].append("Maximum Likelihood")

        # 7. Save result metadata
        save_analysis_result(result, analysis_id)

        flash("Phylogenetic analysis completed successfully.", "success")

        return redirect(
            url_for("results", analysis_id=analysis_id)
        )

    except (
        ValueError,
        RuntimeError,
        OSError,
        subprocess.SubprocessError
    ) as error:

        # Save error information for debugging.
        error_path = analysis_folder / "error.txt"
        error_path.write_text(str(error), encoding="utf-8")

        flash(f"Analysis failed: {error}", "error")

        return redirect(url_for("index"))



@app.route("/download/alignment/<analysis_id>")
def download_alignment(analysis_id):

    if not analysis_id.isalnum():
        abort(400)

    alignment_path = (
        RESULTS_FOLDER / analysis_id / "aligned.fasta"
    )

    if not alignment_path.is_file():
        abort(404)

    return send_file(
        alignment_path,
        as_attachment=True,
        download_name=f"{analysis_id}_alignment.fasta"
    )






@app.route("/results/<analysis_id>")
def results(analysis_id):

    # Validate analysis ID.
    if not analysis_id.isalnum():
        abort(400)

    result_file = RESULTS_FOLDER / f"{analysis_id}.json"

    if not result_file.is_file():
        abort(404)

    try:
        with open(result_file, "r", encoding="utf-8") as file:
            result = json.load(file)

    except (json.JSONDecodeError, OSError):
        abort(500)

    # Ensure the analysis ID is available to the tree loader.
    result["analysis_id"] = analysis_id

    # Report download URL.
    result["report_url"] = (
        url_for("download_report", analysis_id=analysis_id)
        if result.get("report_available")
        else None
    )

    # Alignment download URL.
    result["alignment_download_url"] = (
        url_for("download_alignment", analysis_id=analysis_id)
        if result.get("alignment_available")
        else None
    )

    # Prepare tree visualizations and comparisons.
    result = prepare_tree_results(result)
    result["interpretations"] = (
        generate_evolutionary_interpretations(result)
    )
    return render_template(
        "results.html",
        result=result
    )

def load_analysis_history():

    analyses = []

    for result_file in RESULTS_FOLDER.glob("*.json"):

        try:
            with open(result_file, "r", encoding="utf-8") as file:
                result = json.load(file)

            analysis_id = result.get(
                "analysis_id",
                result_file.stem
            )

            # Only allow IDs that match the results route.
            if not str(analysis_id).isalnum():
                continue

            qc = result.get("qc") or {}

            created_at = result.get(
                "created_at",
                result.get("timestamp", "")
            )

            # Convert ISO timestamps into readable dates.
            if created_at:
                try:
                    parsed_date = datetime.fromisoformat(
                        str(created_at).replace("Z", "+00:00")
                    )

                    created_at = parsed_date.strftime(
                        "%d %b %Y, %I:%M %p"
                    )

                except (ValueError, TypeError):
                    created_at = str(created_at)
            else:
                created_at = "Date unavailable"

            tree_method = result.get(
                "tree_method",
                "Not specified"
            )

            quality_status = result.get(
                "quality_status",
                "Not assessed"
            )

            analyses.append({
                "analysis_id": str(analysis_id),
                "created_at": created_at,
                "total_sequences": result.get(
                    "total_sequences", 0
                ),
                "tree_method": str(tree_method),
                "quality_status": str(quality_status)
            })

        except (json.JSONDecodeError, OSError, TypeError):
            # Ignore corrupted or unreadable result files.
            continue

    # Newest analyses first.
    analyses.sort(
        key=lambda item: item["created_at"],
        reverse=True
    )

    return analyses


@app.route("/history")
def history():

    analyses = load_analysis_history()

    total_analyses = len(analyses)

    completed_analyses = total_analyses

    total_sequences = sum(
        int(item["total_sequences"] or 0)
        for item in analyses
        if str(item["total_sequences"]).isdigit()
    )

    return render_template(
        "history.html",
        analyses=analyses,
        total_analyses=total_analyses,
        completed_analyses=completed_analyses,
        total_sequences=total_sequences
    )


if __name__ == "__main__":
    app.run(debug=True)

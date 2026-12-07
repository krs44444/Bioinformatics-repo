# Repository for Bioinformatics, CISC4080, Fall 2026
# Mammalian Phylogenetic Analysis

**Authors:** Zain Akhtar and Kamil Rampatsingh  
**Institution:** Fordham University  
**Course:** Bioinformatics, Fall 2026  
**Group:** 1

## 1. About

### Research Question

How closely related are domestic dogs and armadillos compared to other mammalian species, based on ten orthologous genetic loci?

### Hypothesis

Domestic dogs will be more closely related to bats and dolphins than to armadillos because dogs, bats, and dolphins belong to the mammalian superorder Laurasiatheria, whereas armadillos belong to Xenarthra.

### Objective

The objective of this project was to reconstruct evolutionary relationships among ten mammalian species using nucleotide sequence data.

We used multiple sequence alignment, maximum likelihood phylogenetic inference, and the multispecies coalescent approach to construct and compare species trees.

We also compared our results with the reference mammalian phylogeny provided in the course repository.

## 2. Dataset

The Group 1 dataset was obtained from the course GitHub repository:

https://github.com/josebarbamontoya/fordham_bioinformatics/tree/main/project_repository/group_1

The dataset contains ten FASTA files representing ten orthologous genetic loci across ten mammalian species.

| Scientific Name | Common Name |
|---|---|
| Canis familiaris | Domestic dog |
| Dasypus novemcinctus | Nine-banded armadillo |
| Myotis brandtii | Brandt's bat |
| Tursiops truncatus | Bottlenose dolphin |
| Pongo abelii | Sumatran orangutan |
| Mus musculus | House mouse |
| Tupaia belangeri | Northern tree shrew |
| Loxodonta africana | African elephant |
| Monodelphis domestica | Gray short-tailed opossum |
| Ornithorhynchus anatinus | Platypus |

The platypus was selected as the outgroup because monotremes diverged before marsupials and placental mammals.

## 3. Repository Organization

| Directory | Description |
|---|---|
| `blast-descriptions/` | BLAST search results for the genetic loci |
| `mafft-results/` | MAFFT alignments generated on Erdos |
| `phylogenomic-analysis/` | IQ-TREE analyses generated on Erdos |
| `colab-analysis/data/` | Original FASTA files |
| `colab-analysis/alignments/` | MAFFT alignments generated in Google Colab |
| `colab-analysis/gene_trees/` | Individual maximum likelihood gene trees |
| `colab-analysis/species_trees/` | Concatenated and ASTRAL species trees |
| `colab-analysis/figures/` | Phylogenetic tree visualizations |
| `colab-analysis/results/` | Summary tables and tree comparisons |

The documented computational notebook is available here:

[Google Colab Analysis Notebook](colab-analysis/Mammalian_Phylogenetic_Analysis.ipynb)

Analyses were performed using both the Fordham Erdos server and Google Colab

## 4. Software and Computational Environment

| Software | Version | Purpose |
|---|---|---|
| Python | 3.13.18 | Data processing and automation |
| Biopython | 1.88 | Sequence and tree manipulation |
| Pandas | 2.2.3 | Organizing results |
| Matplotlib | 3.10.0 | Tree visualization |
| MAFFT | 7.505 | Multiple sequence alignment |
| IQ-TREE | 2.0.7 | Maximum likelihood phylogenetic inference |
| ASTRAL | 5.7.8 | Species tree inference |
| Java | 21.0.13.1 | Running ASTRAL |
| curl | 8.5.0 | Downloading sequence files |
| NCBI BLAST | Web version | Gene identification |

Erdos and Google Colab provided a Linux-based environment for running the computational analyses.

The commands below describe the main workflow. The accompanying notebook contains the complete Python code, automation loops, validation checks, and saved execution outputs.

## 5. Data Acquisition and Validation

### 5.1 Creating Project Directories

The project directories were created using Linux commands.

```bash
mkdir -p mammal_project/{data,blast_results,alignments,gene_trees,species_trees,figures,results,scripts}
```

The `-p` option creates the required directories without returning an error if they already exist.

### 5.2 Downloading FASTA Files

The original FASTA files were downloaded from the course repository

The following Python loop was executed in Google Colab:

```python
for i in range(1, 11):
    filename = f"locus_{i:02d}.fasta"
    url = f"https://raw.githubusercontent.com/josebarbamontoya/fordham_bioinformatics/main/project_repository/group_1/{filename}"

    !curl -fL "{url}" -o "mammal_project/data/{filename}"
```

The curl options were:

- `-f`: Return an error if the download fails.
- `-L`: Follow URL redirects.
- `-o`: Specify the output filename.

The downloaded files were inspected using:

```bash
ls -lh mammal_project/data
head -n 10 mammal_project/data/locus_01.fasta
```

### 5.3 Dataset Validation

Biopython was installed using:

```bash
pip install -q biopython
```

The FASTA files were read using the SeqIO module.

```python
from Bio import SeqIO
from pathlib import Path

data_dir = Path("mammal_project/data")
files = sorted(data_dir.glob("*.fasta"))

expected_species = {
    record.id for record in SeqIO.parse(files[0], "fasta")
}

assert len(files) == 10
assert len(expected_species) == 10

for file in files:
    records = list(SeqIO.parse(file, "fasta"))
    assert len(records) == 10
    assert {record.id for record in records} == expected_species
```

Validation confirmed that all ten loci contained the same ten mammalian species.

## 6. Gene Identification Using BLAST

### 6.1 Method

NCBI Nucleotide BLAST was used to identify the genes represented by the ten loci.

BLAST compares a query sequence with sequences in a reference database to identify significant similarities.

NCBI BLAST:

https://blast.ncbi.nlm.nih.gov/

For loci 07–10, the following code was used to prepare the sequences:

```python
from Bio import SeqIO
from pathlib import Path

query_dir = Path("mammal_project/blast_queries")
query_dir.mkdir(exist_ok=True)

for i in range(7, 11):
    locus = f"locus_{i:02d}"

    records = SeqIO.parse(
        f"mammal_project/data/{locus}.fasta", "fasta"
    )

    for record in records:
        if record.id == "Canis_familiaris":
            SeqIO.write(
                record,
                query_dir / f"{locus}_query.fasta",
                "fasta"
            )
            print(locus, record.id, len(record.seq))
            break
```

The extracted FASTA files were downloaded and submitted to the NCBI BLAST website.

### 6.2 BLAST Settings

The following settings were used: 

- Program: Nucleotide BLAST (BLASTN)
- Algorithm: Megablast
- Database: Reference RNA sequences (refseq_rna)
- Organism restriction: None
- Maximum target sequences: 100

Megablast was selected because we expected the sequences to have highly similar matches in the reference database.

### 6.3 Gene Identification Results

| Locus | Gene Symbol | Gene Name | Biological Function |
|---|---|---|---|
| 01 | CHORDC1 | Cysteine and histidine-rich domain containing 1 | Protein folding and cellular regulation |
| 02 | XPNPEP1 | X-prolyl aminopeptidase 1 | Degradation of proline-containing peptides |
| 03 | EPHA7 | EPH receptor A7 | Cell signaling and development |
| 04 | PCARE | Photoreceptor cilium actin regulator | Regulation of photoreceptor cilia |
| 05 | TASOR | Transcription activation suppressor | Epigenetic gene silencing |
| 06 | DIDO1* | Death inducer-obliterator 1 | Cell cycle regulation and cellular differentiation |
| 07 | DSCAM | DS cell adhesion molecule | Neuronal adhesion and axon guidance |
| 08 | TEP1 | Telomerase-associated protein 1 | Telomerase association and RNA stabilization |
| 09 | VCAN | Versican | Extracellular matrix organization |
| 10 | CHD7 | Chromodomain helicase DNA-binding protein 7 | Chromatin remodeling and gene regulation |

## 7. Multiple Sequence Alignment

### 7.1 Installing MAFFT

```bash
apt-get install -y -qq mafft
mafft --version
```

### 7.2 Alignment Method

MAFFT was used to align the sequences from each locus.

Multiple sequence alignment allows corresponding nucleotide positions to be compared across different species.

An example command for locus 01 is:

```bash
mafft --auto --thread 2 mammal_project/data/locus_01.fasta > mammal_project/alignments/locus_01_aligned.fasta
```

The options were:

- `--auto`: Automatically select an alignment strategy.
- `--thread 2`: Use two CPU threads.
- `>`: Redirect the alignment output into a FASTA file.

A Bash loop was  used on Erdos. This workflow is documented in the MAFFT results directory.

MAFFT was selected because it provides efficient and accurate multiple sequence alignment. Alternative programs include MUSCLE and Clustal Omega.

### 7.3 Alignment Results

Biopython was used to calculate the alignment length and percentage of gaps in each alignment.

The gap percentage was calculated by dividing the total number of gap characters by the total number of positions across all aligned sequences and multiplying by 100.

| Locus | Number of Species | Alignment Length (bp) | Gaps (%) |
|---|---:|---:|---:|
| 01 | 10 | 999 | 15.35 |
| 02 | 10 | 1998 | 4.74 |
| 03 | 10 | 2995 | 1.65 |
| 04 | 10 | 3969 | 18.03 |
| 05 | 10 | 4977 | 22.08 |
| 06 | 10 | 6909 | 20.88 |
| 07 | 10 | 6003 | 5.44 |
| 08 | 10 | 7893 | 12.84 |
| 09 | 10 | 10250 | 18.68 |
| 10 | 10 | 9000 | 6.09 |
| Total | 10 | 54993 | — |

The alignment lengths ranged from 999 to 10,250 nucleotide sites.

All ten alignments were retained for subsequent phylogenetic analysis.

No additional alignment trimming was performed.

Gap percentages were recorded as a possible indicator of limitations in the sequence data, although gap percentage alone does not determine alignment quality.

## 8. Maximum Likelihood Gene Trees

### 8.1 Installing IQ-TREE

```bash
apt-get install -y -qq iqtree
iqtree2 --version
```

### 8.2 Phylogenetic Inference

IQ-TREE was used to estimate a maximum likelihood gene tree for each locus.

Maximum likelihood estimates the tree that best explains the observed sequence data under a specified model of sequence evolution.

The following command was used for locus 01:

```bash
iqtree2 \
-s mammal_project/alignments/locus_01_aligned.fasta \
-m MFP \
-B 1000 \
-T 2 \
-seed 42 \
-pre mammal_project/gene_trees/locus_01
```

The options were:

- `-s`: Specify the input alignment.
- `-m MFP`: Use ModelFinder to select a best-fitting substitution model.
- `-B 1000`: Perform 1,000 ultrafast bootstrap replicates.
- `-T 2`: Use two CPU threads.
- `-seed 42`: Specify a random seed.
- `-pre`: Specify the output filename prefix.

The same procedure was repeated for the remaining nine loci using a Python loop.

ModelFinder selected substitution models using the Bayesian Information Criterion (BIC).

Maximum likelihood was selected because it explicitly models nucleotide evolution and allows different substitution models to be used for different loci.

Alternative approaches include maximum parsimony, neighbor joining, and Bayesian phylogenetic inference.

### 8.3 Gene Tree Results

| Locus | Gene | Best-Fitting Model | Log-likelihood |
|---|---|---|---:|
| 01 | CHORDC1 | HKY+F+G4 | -3315.793 |
| 02 | XPNPEP1 | K2P+G4 | -8067.257 |
| 03 | EPHA7 | TIM+F+R2 | -9803.373 |
| 04 | PCARE | K3Pu+F+G4 | -23481.539 |
| 05 | TASOR | TPM3+F+G4 | -17705.861 |
| 06 | DIDO1* | GTR+F+I+G4 | -37695.489 |
| 07 | DSCAM | TIM3+F+R3 | -23011.012 |
| 08 | TEP1 | TIM2+F+G4 | -43123.992 |
| 09 | VCAN | TIM+F+I+G4 | -51838.303 |
| 10 | CHD7 | GTR+F+I+G4 | -36265.608 |

The model components describe different assumptions about nucleotide substitution and evolutionary rate variation.

For example:

- `+F` represents empirical nucleotide frequencies.
- `+G4` represents gamma-distributed rate variation across four categories.
- `+I` represents a proportion of invariant sites.
- `+R` represents a FreeRate model of rate variation.

The best-fitting models and log-likelihood values were extracted from the IQ-TREE log files using Python.

The results were combined with the alignment statistics and exported as a CSV file.

All ten gene trees contained the expected ten mammalian species.

## 9. Partitioned Concatenation Analysis

### 9.1 Concatenating the Alignments

The ten individual alignments were combined into a single alignment.

Biopython was used to match sequences by their species identifiers so that sequences belonging to the same species were concatenated correctly.

The combined alignment contained:

- 10 mammalian species
- 10 genetic loci
- 54,993 nucleotide sites

A NEXUS partition file was generated to specify the positions and substitution model of each locus.

| Locus | Partition Positions |
|---|---|
| 01 | 1–999 |
| 02 | 1000–2997 |
| 03 | 2998–5992 |
| 04 | 5993–9961 |
| 05 | 9962–14938 |
| 06 | 14939–21847 |
| 07 | 21848–27850 |
| 08 | 27851–35743 |
| 09 | 35744–45993 |
| 10 | 45994–54993 |

The individual best-fitting substitution models were retained in the partition file.

The concatenated alignment and partition file are available in the species trees directory.

### 9.2 Concatenated Maximum Likelihood Tree

IQ-TREE was used to estimate a single phylogenetic tree from the concatenated alignment.

```bash
iqtree2 \
-s mammal_project/species_trees/concatenated.fasta \
-p mammal_project/species_trees/partitions.nex \
-B 1000 \
-T 2 \
-seed 42 \
-pre mammal_project/species_trees/concatenated_ML
```

The `-p` option specifies an edge-proportional partitioned analysis.

This allows different partitions to have their own substitution models and relative evolutionary rates while sharing a common tree topology.

Partitioning was selected because different genes may evolve under different substitution processes.

### 9.3 Log-likelihood Comparison

| Analysis | Log-likelihood |
|---|---:|
| Sum of individual gene trees | -254308.227 |
| Concatenated maximum likelihood tree | -255787.552 |
| Difference | 1479.325 |

The sum of the individual gene tree log-likelihoods was higher than the log-likelihood of the concatenated tree.

The individual gene trees were allowed to have independently estimated topologies and branch lengths, whereas the concatenated analysis imposed a shared topology and additional constraints on branch lengths.

The higher combined gene tree likelihood is therefore expected and does not independently demonstrate incomplete lineage sorting.

## 10. Species Tree Inference Using ASTRAL

### 10.1 Installing ASTRAL

ASTRAL was downloaded from its GitHub repository.

```bash
java -version

wget -q https://github.com/smirarab/ASTRAL/raw/master/Astral.5.7.8.zip -O /tmp/Astral.5.7.8.zip

unzip -o -q /tmp/Astral.5.7.8.zip
```

### 10.2 Preparing Gene Trees

The ten individual maximum likelihood gene trees were combined into one Newick file.

```python
astral_input = species_tree_dir / "all_gene_trees.tre"

tree_files = sorted(gene_tree_dir.glob("*.treefile"))

with open(astral_input, "w") as out:
    for file in tree_files:
        out.write(file.read_text().strip() + "\n")
```

This created an input file containing the ten individual gene trees.

### 10.3 Running ASTRAL

```bash
java -jar Astral/astral.5.7.8.jar \
-i mammal_project/species_trees/all_gene_trees.tre \
-o mammal_project/species_trees/astral_species.tre \
-t 3 \
2> mammal_project/species_trees/astral.log
```

The options were:

- `-i`: Specify the input gene tree file.
- `-o`: Specify the output species tree.
- `-t 3`: Request detailed branch annotations.
- `2>`: Redirect diagnostic output into a log file.

ASTRAL estimates a species tree by maximizing agreement between the quartets found in the individual gene trees.

Unlike concatenation, ASTRAL uses gene trees as input rather than combining nucleotide alignments.

It was selected because it can account for differences between gene histories under the multispecies coalescent framework.

### 10.4 ASTRAL Results

| Measurement | Result |
|---|---:|
| Input gene trees | 10 |
| Mammalian species | 10 |
| Matching quartets | 1797 |
| Total quartets | 2100 |
| Normalized quartet score | 0.8557 |

The normalized quartet score was approximately 85.57%.

This indicates substantial agreement between the inferred species tree and the input gene trees.

However, the quartet score is not a direct measure of species tree accuracy.

## 11. Tree Rooting and Visualization

Both species trees were rooted using the platypus, Ornithorhynchus anatinus, as the outgroup.

The Bio.Phylo module in Biopython was used to read and manipulate the Newick trees.

Branch support values were preserved during rooting by matching the species groups associated with each branch.

Matplotlib and Bio.Phylo were used to visualize the trees.

The concatenated maximum likelihood tree displays ultrafast bootstrap support values, whereas the ASTRAL tree displays local posterior probabilities.

These two support measures have different statistical interpretations and should not be treated as directly equivalent.

### 11.1 Concatenated Maximum Likelihood Tree

![Concatenated Maximum Likelihood Tree](colab-analysis/figures/concatenated_ML_tree.png)

### 11.2 ASTRAL Species Tree

![ASTRAL Species Tree](colab-analysis/figures/astral_species_tree.png)

### 11.3 Species Tree Comparison

![Species Tree Comparison](colab-analysis/figures/species_tree_comparison.png)

The side-by-side comparison uses equal branch lengths for visual clarity.

These diagrams should therefore be interpreted based on topology rather than evolutionary distance.

## 12. Robinson–Foulds Distance

The Robinson–Foulds (RF) distance was used to compare the topologies of the two rooted species trees.

The method compares the clades present in each tree.

Python sets were used to identify shared clades and clades unique to each tree.

The RF distance was calculated as follows:

```python
shared = ml_clades & astral_clades

ml_only = ml_clades - astral_clades
astral_only = astral_clades - ml_clades

rf_distance = len(ml_only) + len(astral_only)

normalized_rf = rf_distance / (
    len(ml_clades) + len(astral_clades)
)
```

### Results

| Measurement | Result |
|---|---:|
| Shared clades | 8 |
| ML-only clades | 0 |
| ASTRAL-only clades | 0 |
| Rooted RF distance | 0 |
| Normalized RF distance | 0 |

The RF distance of zero indicates that the concatenated maximum likelihood tree and ASTRAL tree have identical branching structures.

This does not mean that they have identical branch lengths or identical branch support.

It also does not establish that either tree is completely correct.

## 13. Hypothesis Testing

Our hypothesis predicted that domestic dogs would be more closely related to bats and dolphins than to armadillos.

To evaluate this hypothesis, the rooted individual gene trees were examined using Biopython.

The common ancestor shared by the dog and bat was compared with the common ancestor shared by the dog and armadillo.

The same comparison was performed for the dog and dolphin.

| Evolutionary Relationship | Gene Trees Supporting Relationship |
|---|---:|
| Dog closer to bat than armadillo | 10/10 |
| Dog closer to dolphin than armadillo | 10/10 |

Both species trees supported the hypothesis.

All ten individual gene trees also supported both predicted relationships.

These comparisons evaluate relative evolutionary relationships based on shared ancestry rather than directly measuring genome-wide genetic similarity.

## 14. Comparison with the Reference Mammalian Phylogeny

The inferred species trees were visually compared with the OrthoMaM reference phylogeny provided in the course repository.

[Reference Mammalian Phylogeny](https://github.com/josebarbamontoya/fordham_bioinformatics/blob/main/project_repository/orthomam_tree.jpg)

### 14.1 Agreements

Our inferred trees recovered several major mammalian evolutionary relationships:

- Dogs, bats, and dolphins were grouped within Laurasiatheria.
- Orangutans, mice, and tree shrews were grouped within Euarchontoglires.
- The opossum diverged before the sampled placental mammals.
- The platypus represented the earliest-diverging lineage in our rooted trees.

These relationships are consistent with the major mammalian groups represented in the reference phylogeny.

### 14.2 Differences

Some branching relationships differed from the reference phylogeny.

The reference tree places dogs and dolphins closer to one another than either is to bats among these three sampled species.

Our inferred trees instead grouped bats and dolphins together, with dogs branching earlier within the sampled Laurasiatheria.

The reference tree also groups Afrotheria and Xenarthra together relative to Boreoeutheria.

Our inferred trees instead placed the elephant as the earliest-diverging sampled placental mammal, followed by the armadillo.

Despite these differences, both our trees and the reference phylogeny support the central hypothesis.

The reference comparison was performed visually. The calculated RF distance of zero refers only to our concatenated and ASTRAL trees.

## 15. Discussion

### 15.1 Agreement Between Methods

The concatenated maximum likelihood and ASTRAL approaches produced identical species tree topologies.

This agreement suggests that the overall phylogenetic signal in the ten loci was sufficient to recover a consistent species tree using both methods.

However, agreement between two methods does not eliminate the possibility of shared systematic errors.

### 15.2 Differences in Branch Support

Although the topologies were identical, branch support differed between the two methods.

For example, the grouping of bats and dolphins received stronger support in the concatenated analysis than in the ASTRAL analysis.

The placement of the armadillo relative to other placental mammals also received comparatively weaker support.

These differences indicate that some evolutionary relationships remain uncertain.

### 15.3 Incomplete Lineage Sorting

Incomplete lineage sorting occurs when ancestral genetic variation persists across successive speciation events.

As a result, the evolutionary history of an individual gene may differ from the evolutionary history of the species.

ASTRAL addresses this issue through the multispecies coalescent framework.

Although incomplete lineage sorting may contribute to differences among gene trees, our analysis does not establish it as the specific cause of the observed differences.

### 15.4 Limitations

Several factors may explain differences between our inferred species trees and the reference phylogeny:

- Only ten genetic loci were analyzed.
- Some alignments contained relatively high percentages of gaps.
- Individual gene trees may contain estimation errors.
- Substitution models may not fully describe nucleotide evolution.
- Differences in nucleotide composition may affect phylogenetic inference.
- Incomplete lineage sorting may produce conflicting gene histories.
- Limited species sampling may affect the resolution of some evolutionary relationships.

The ASTRAL analysis was also based on only ten input gene trees, which limits the amount of information available for estimating species relationships and branch support.

Future studies could include more genetic loci, additional mammalian species, alignment filtering, and alternative models of sequence evolution.

## 16. Computational Challenges and Troubleshooting

### 16.1 MAFFT Execution Error

The initial attempt to automate MAFFT returned a computational error.

The installation was checked using:

```bash
which mafft
mafft --version
```

A direct alignment test was then performed:

```bash
mafft --auto --thread 2 mammal_project/data/locus_01.fasta > /tmp/test_alignment.fasta
```

The direct test completed successfully.

The Python loop was modified to capture diagnostic output and report errors if MAFFT failed.

All ten alignments were subsequently generated successfully.

The exact cause of the initial error was not determined.

### 16.2 BLAST Query Submission

During the BLAST search for locus 08, the results initially displayed the query length and gene identity from locus 07.

The FASTA files were checked using Biopython to confirm their sequence lengths and starting nucleotide sequences.

| Locus | Domestic Dog Query Length (bp) |
|---|---:|
| 07 | 5328 |
| 08 | 7455 |
| 09 | 10155 |
| 10 | 8982 |

Opening a fresh browser session resolved the submission problem.

The query length displayed by NCBI was checked against the original sequence length before accepting each subsequent result.

### 16.3 Computational Reproducibility

The software versions and random seed were recorded to improve reproducibility.

Small numerical differences in log-likelihood values were observed after rerunning the analysis.

The latest run was selected for reporting the numerical results in this README.

The scientific conclusions and agreement between the two species tree topologies remained unchanged.

## 17. Conclusion

The results support our hypothesis that domestic dogs are more closely related to bats and dolphins than to armadillos.

Both species tree inference methods recovered identical topologies, with a Robinson–Foulds distance of zero.

All ten individual gene trees supported the predicted evolutionary relationships.

Although some branching relationships differed from the reference mammalian phylogeny, the major evolutionary relationships and the central hypothesis were supported.

This project demonstrates how sequence alignment, substitution models, maximum likelihood, and multispecies coalescent methods can be combined to investigate evolutionary relationships among mammals.

## 18. References

1. Altschul, S. F., et al. (1990). Basic local alignment search tool. Journal of Molecular Biology, 215(3), 403–410.  
   https://doi.org/10.1016/S0022-2836(05)80360-2

2. Katoh, K., & Standley, D. M. (2013). MAFFT multiple sequence alignment software version 7: Improvements in performance and usability. Molecular Biology and Evolution, 30(4), 772–780.  
   https://doi.org/10.1093/molbev/mst010

3. Minh, B. Q., et al. (2020). IQ-TREE 2: New models and efficient methods for phylogenetic inference in the genomic era. Molecular Biology and Evolution, 37(5), 1530–1534.  
   https://doi.org/10.1093/molbev/msaa015

4. Kalyaanamoorthy, S., et al. (2017). ModelFinder: Fast model selection for accurate phylogenetic estimates. Nature Methods, 14, 587–589.  
   https://doi.org/10.1038/nmeth.4285

5. Hoang, D. T., et al. (2018). UFBoot2: Improving the ultrafast bootstrap approximation. Molecular Biology and Evolution, 35(2), 518–522.  
   https://doi.org/10.1093/molbev/msx281

6. Zhang, C., Rabiee, M., Sayyari, E., & Mirarab, S. (2018). ASTRAL-III: Polynomial time species tree reconstruction from partially resolved gene trees. BMC Bioinformatics, 19, 153.  
   https://doi.org/10.1186/s12859-018-2129-y

7. Cock, P. J. A., et al. (2009). Biopython: Freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics, 25(11), 1422–1423.  
   https://doi.org/10.1093/bioinformatics/btp163

8. Robinson, D. F., & Foulds, L. R. (1981). Comparison of phylogenetic trees. Mathematical Biosciences, 53(1–2), 131–147.

9. National Center for Biotechnology Information. NCBI BLAST and RefSeq databases.  
   https://blast.ncbi.nlm.nih.gov/  
   https://www.ncbi.nlm.nih.gov/refseq/

10. Fordham University Bioinformatics Course Repository. Group 1 dataset and reference mammalian phylogeny.  
    https://github.com/josebarbamontoya/fordham_bioinformatics

11. OrthoMaM: Orthologous Mammalian Markers.  
    https://orthomam.mbb.cnrs.fr/

## 19. Use of Artificial Intelligence

Claude was used to assist with formatting Python code, debugging, interpreting results, and organizing the documentation.

AI assistance was used to support the computational workflow and documentation, not complete it. The numerical results were obtained from personal analyses.

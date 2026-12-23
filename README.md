# Inherited lifestyle, acquired toolkit: independent assembly of glycan enzymes in three sister gut clades of Opitutales (Verrucomicrobiota)

Analysis code for a manuscript describing four families and five genera in the order
Opitutales — built around the GTDB placeholder family UBA953 — together with the
comparative analysis that accompanies the description.

> **Status:** manuscript in preparation, written in Portuguese and awaiting translation.
> The code's prose is in English: every docstring, comment and printed message. What stays
> in Portuguese is listed under "Portuguese that stays" below — it is data, not prose.

## What the work does

It starts from a census of 441 public genomes of the family, reconstructs the phylogeny
with 77 outgroup Opitutales, and asks what separates the clades that live in animal guts
from the one that lives in fresh water. Three findings carry the paper:

1. **The ancestor of the family was host-associated**, with a single transition to fresh
   water and none in the other direction.
2. **The three gut clades assembled their glycan-degradation repertoires independently**,
   and from different sources — one from outside the order, two from within it.
3. **Extreme genome reduction happened once among the sampled Opitutales**, in a single
   sister clade of host-associated genomes below 1.1 Mb. This family never went through it,
   and its biosynthetic completeness is what Opitutales of its genome size show in any
   habitat.

The second is the reason for the title. The third replaces an earlier claim that the family
had retained biosynthesis where gut relatives lost it: the gut outgroup turned out to hold
two populations separated by genome size, and the reduced one is a single clade, so that
comparison was pseudoreplicated. `uba953_53_reduction_events.py` is the test that settled it,
and `uba953_52_outgroup_diagnosis.py` is what showed the reduced genomes are genuinely
reduced rather than badly annotated.

## What this code is, and is not

This is the analysis exactly as it ran, not a packaged tool. Two consequences
worth stating before anyone clones it.

**Paths are absolute and belong to one machine.** 42 of the 63 scripts carry
`/home/mestre-leandro/...` for the project directory, the reference databases
(`db/kofam`, `db/pfam`, the GTDB metadata) and a conda environment. They are
left as they ran rather than parameterised, because code that matches the run
documents the result, and a refactor that nobody executed does not. To reuse
them, edit the constants at the top of each script; they are all in the first
twenty lines.

**The numbering has gaps**: 2, 6, 26, 45 and 51 are absent. Those steps were
written, run and then dropped or folded into neighbours during the analysis.
The numbers were not reused, so a gap means a discarded step and never a
missing file.

**Checking that these are the files that produced the results.** The scripts
were delivered loose and run from a downloads folder while this repository was
edited separately, so the two could in principle diverge. `MANIFEST.sha256`
holds a content hash of every script, and `verificar_manifesto.py` compares
them against any other folder:

```bash
python3 verificar_manifesto.py              # against ~/Downloads
python3 verificar_manifesto.py OTHER_DIR
```

`atualizar_github.sh` replaces a clone's contents with a given copy of this
repository and stops before committing: it refuses to run on a dirty clone,
searches the history for an address that should not be published, lists files
the clone has and the copy does not without deleting them, and checks the
result against the manifest.

```bash
bash atualizar_github.sh CLONE_OR_URL PACKAGE_DIR
```

It reports which files are identical, which differ with both hashes, and
whether the manifest itself has gone stale. It changes nothing.

## Layout

```
scripts/    the analysis, numbered in the order it was run
figures/    the scripts that draw the figures and compute the in-text tables
logs/       output of the two longest runs, kept for the record
```

`scripts/` is deliberately flat: **four scripts import from script 24**
(`from uba953_24_read_trees import parse, dijkstra`), so splitting them into
subdirectories would break those imports. They resolve it from their own directory, so the
four run from anywhere. `figures/` imports nothing from `scripts/` and is safe to move.

## Requirements

**External programs**, expected on `PATH` or at the paths fixed in the scripts:
GToTree, IQ-TREE 3, skani, DIAMOND, prodigal, HMMER (`hmmsearch`), MMseqs2, FastTree.

**Databases** downloaded locally: GTDB metadata (`bac120_metadata.tsv.gz`), KOfam
(profiles and `ko_list`), Pfam-A, dbCAN.

**Python** 3.8 or later. The scripts use only the standard library, except `supplement.py`
and `seqcode_gaps.py`, which need `openpyxl`, and the scripts in `figures/`, which need
matplotlib, plus numpy for `figures/table1.py`.

Four scripts query NCBI E-utilities — `uba953_01_census.py`, `uba953_15_ancestral.py`,
`uba953_19_source.py` and `seqcode_gaps.py`, the last also the ENA browser API. They read
the contact details NCBI asks for from the environment, never from the source, so that
nothing personal is committed:

```bash
export NCBI_EMAIL="you@example.org"
export NCBI_API_KEY="..."        # optional, raises the rate limit
```

Left unset, those scripts warn and run without a contact; NCBI may then throttle them
harder.

## Before running: hardcoded paths

The scripts were written for one machine and carry absolute paths. **None runs without
adjustment.** The ones that appear are:

| path | what it is |
|---|---|
| `/home/mestre-leandro/uba953` | project directory (`PROJ`), where results are written |
| `/var/tmp/uba953_anot` | working directory (`TRAB`): `faa/`, `gff/`, `bio/`, intermediates |
| `/home/mestre-leandro/db` | databases: GTDB, KOfam, Pfam, dbCAN |
| `/home/mestre-leandro/micromamba/envs/*/bin` | binaries in micromamba environments |
| `/media/mestre-leandro/TOSHIBA EXT` | external drive used for part of the analysis |

`TRAB` under `/var/tmp` is cleared on some reboots; if the intermediates disappear, the
steps that produce them have to run again. The most expensive is the `hmmsearch` in
script 21.

## Order of execution

The numbering is the chronological order in which the analyses were done, and the
dependencies follow it. The grouping below is thematic.

### Census and genome retrieval

| script | what it does |
|---|---|
| `uba953_01_census.py` | Census of a GTDB taxon: genomes, quality, habitat, deposit independence. |
| `uba953_02_download.sh` | Downloads the family's genomes from the census of step 1. |
| `uba953_06_move.sh` | Moves the project to the external drive, with a space-free path. |

### Structure, ANI/AAI and phylogeny

| script | what it does |
|---|---|
| `uba953_03_structure.py` | ANI, species clusters and AAI between representatives. |
| `uba953_04_phylogeny.py` | Phylogenomics with outgroup Opitutales. |
| `uba953_05_tree.py` | Phylogenomic tree, working around GToTree's path-with-spaces bug. |
| `uba953_07_read_tree.py` | Tests on the tree the partitions that AAI suggested. |
| `uba953_43_reduce.py` | Builds a reduced alignment so the PMSF analysis fits in memory. |
| `uba953_44_read_guide.py` | Reads a tree's topology: genus monophyly and branching order. |

### Genome size, density and gene remnants

| script | what it does |
|---|---|
| `uba953_08_streamlining.py` | Genome size, GC and coding density per clade and habitat. |
| `uba953_09_confounder.py` | Tests whether the coding-density difference is an assembly artefact. |
| `uba953_10_tests.py` | Mann-Whitney and Spearman, dependency-free. |
| `uba953_11_intergenic.py` | Intergenic spacer distribution per clade, via prodigal. |
| `uba953_12_pseudo.py` | Long intergenic spacers vs outgroup proteins (DIAMOND blastx). |
| `uba953_13_gc.py` | GC of long spacers against genome GC, per clade. |
| `uba953_14_gc_control.py` | Is the GC delta an effect of habitat or of genomic GC? |

### Pangenome and functional annotation

| script | what it does |
|---|---|
| `uba953_16_pangenome.py` | Proteins, clustering into homolog families, differential prevalence. |
| `uba953_17_gain_loss.py` | Are the exclusive families recent gain or loss from the ancestor? |
| `uba953_18_function.py` | Functional annotation of differential representatives (KO, Pfam, CAZy). |
| `uba953_19_source.py` | Provenance of each basal-clade genome: project, host, source. |
| `uba953_20_background.py` | Baseline: Pfam enrichment against non-differential families. |
| `uba953_21_biosynthesis.py` | Completeness of biosynthetic pathways per clade. |
| `uba953_22_cazy.py` | CAZy profile per clade, whole proteomes. |

### Glycan enzymes and the origin of the repertoire

| script | what it does |
|---|---|
| `uba953_23_mucinase.py` | Origin of the mucin enzymes: horizontal transfer or internal innovation? |
| `uba953_24_read_trees.py` | Reads the gene trees: whose neighbours are the gut enzymes? |
| `uba953_25_trees.py` | Redoes alignment and tree for the glycan families. |
| `uba953_26_ext_cazy.sh` | Extracts CAZy hits for the outgroup genomes. |
| `uba953_31_trees77.py` | Redoes the glycan trees with all 77 outgroup Opitutales. |
| `uba953_37_permutation.py` | Permutation test on fixed topology: are the reference genomes closer than chance? |
| `uba953_38_permutation_clade.py` | The same permutation, broken down per clade and per enzyme family. |

### Lifestyle: motility, defence, adherence, pH

| script | what it does |
|---|---|
| `uba953_29_motility.py` | Motility, chemotaxis, pili and stress response, per clade. |
| `uba953_30_domains.py` | Pili, two-component systems and stress: Pfam domains, one by one. |
| `uba953_32_gut_core.py` | Families shared by the three gut clades: ancestral or acquired? |
| `uba953_33_anoxia.py` | Are the 81 ancestral families enriched in gut outgroups? |
| `uba953_34_competition.py` | Secretion and defence: T6SS, T4SS, restriction-modification, CRISPR, TA. |
| `uba953_35_defence.py` | Defence systems per clade, KOs selected by name. |
| `uba953_36_rm_pfam.py` | Confirms restriction-modification and CRISPR by Pfam domain. |
| `uba953_39_adherence.py` | Adherence machinery: pili, adhesins, surface anchoring, EPS. |
| `uba953_40_count_adherence.py` | Counts the adherence machinery from the domtbl files. |
| `uba953_41_breakdown.py` | Breaks the two groups that matter down by domain. |
| `uba953_42_pepcterm.py` | Two checks on PEP-CTERM, before any claim about it enters the text. |
| `uba953_47_acid.py` | Defence against low pH in the family's clades and the 77 outgroups. |
| `uba953_48_acid2.py` | The other four low-pH protection mechanisms. |
| `uba953_49_hopanoid.py` | The hopanoid pathway, left out of script 48. |

### Environmental distribution

| script | what it does |
|---|---|
| `uba953_27_mgnify.py` | The family in MGnify's genome catalogues: which biomes? |
| `uba953_28_mgnify_aai.py` | Where the MGnify genomes fall inside the family. |
| `uba953_46_panel_b.py` | Relative abundance per environment, summarised for panel 1b. |

### Ancestral reconstruction and maintenance

| script | what it does |
|---|---|
| `uba953_15_ancestral.py` | First pass: habitat coding of the outgroups and ancestral state. |
| `ancestral.py` | Ancestral metabolic content by three parsimony procedures compared against each other. Supersedes and extends script 15. |
| `maintenance.py` | Whether the ancestral pathways are maintained or merely not yet lost: genomic cost, gene remnants in the absent steps, codon-usage bias. |

### Nomenclature and supplement

| script | what it does |
|---|---|
| `seqcode_gaps.py` | Fills the gaps the SeqCode registry requires for the type genomes: GC computed locally from the `.fna`, and source material resolved through NCBI and ENA. |
| `supplement.py` | Assembles the whole supplement into a single `.xlsx`, in English. |
| `uba953_50_fig2_data.py` | Gathers the data for the three panels of Figure 2. |
| `uba953_52_outgroup_diagnosis.py` | Tells a broken annotation from a genuinely reduced genome, using genome size, protein density, KO count and module count. Written after six outgroup genomes were wrongly called annotation failures. |
| `uba953_53_reduction_events.py` | Asks how many independent reduction events the data require: derives the reduced set from the annotation (zero complete modules), maps it onto the phylogeny, tests monophyly, and runs Fitch parsimony on the reduced/not-reduced character. |
| `uba953_54_rerun_chain.py` | Re-runs everything downstream of the corrected biosynthetic annotation, in order, and reports what moved in the ancestral reconstruction. Does not cover scripts 29 and 34, which Figure 4 needs. |
| `uba953_55_rerun_figure4.py` | Re-runs the motility and competition searches over the corrected proteome and redraws Figure 4. Installs `proteomas_v2.faa` under the canonical name and moves the stale hmmsearch tables aside, without which both scripts silently reuse the old 37-genome result. |
| `uba953_56_secretion_counts.py` | Counts genomes carrying each secretion system and each motility set, which scripts 29 and 34 report only as group means. Absence is computed against the genome universe, since the competition table only writes rows for KOs that are present. |

### Figures and in-text tables

| script | what it does |
|---|---|
| `figures/figure1.py` | Figure 1: ecological distribution of the family in Sandpiper. a) habitat composition of the metagenomic runs, per taxon; b) relative abundance per habitat class. |
| `figures/figureS2.py` | Supplementary Figure 2, the size control: a) complete modules against estimated genome size, every annotated genome; b) the matched 1.5-2.5 Mb band as strips with median ticks. |
| `figures/figure2.py` | Figure 2: a) phylogenomic tree of the family with support; b) AAI matrix between the five genera. |
| `figures/figure3.py` | Figure 3: genome architecture, four panels. a) estimated genome size; b) coding density; c) intergenic spacers per Mb; d) spacers with a protein hit. |
| `figures/figure4.py` | Figure 4: a) flagellar structural genes; b) chemotaxis genes; c) secretion systems per clade. |
| `figures/table1.py` | Census per clade; the numbers quoted in the Results. |
| `figures/table2.py` | Proposed taxonomy, counts and type-genome candidates from the census and tree. |
| `figures/table3.py` | Biosynthetic autonomy per clade, best route per product. |

Figures are written as PDF, tables as TSV. The tables were moved out of the manuscript
text into the supplement; the scripts stay because the numbers reported in the Results come
from them.

## Reproducing the central claim

The biosynthetic-retention result can be checked without rerunning the phylogeny, provided
the annotation (`kofam.tbl`, the `faa/` proteomes) is in place:

```bash
python3 scripts/ancestral.py                     # -> 20_figuras/ancestral_modulos.tsv
python3 scripts/maintenance.py                    # reads the file above
```

`ancestral.py` locates the tree by content rather than by file name: it scans for
`*.tree`/`*.treefile` and takes the one whose tips carry `GCA_`/`GCF_` accessions and
include both family and outgroup members. `--arvore` forces a path. With no tree it
degrades to the collapsed-genus procedure and says so.

`maintenance.py` writes four tables: genomic cost, gene remnants found in absent steps,
truncated present steps, and codon usage.

## Portuguese that stays

The docstrings, comments and printed output are in English. Four things are deliberately
not translated, because in this codebase they are **data rather than prose**, and changing
them would either break the chain between scripts or invalidate intermediate files that
already exist on disk:

**Column names in the TSVs.** About twenty scripts read upstream columns by name, so these
are a contract. `clado` = clade · `genero` = genus · `especie` = species ·
`modulo` = module · `completude` = completeness · `habitat` = habitat · `fonte` = source ·
`categoria` = category · `nome` = name · `limiar` = threshold · `genes` = genes ·
`presente`/`ausente`/`ambiguo` = present/absent/ambiguous · `mrca_enxertada` = grafted MRCA.

**Category values written into those columns.** Script 15 writes habitat as `hospedeiro`
(host), `sedimento` (sediment), `solo` (soil), `engenhado` (engineered), `agua doce`
(freshwater) and `agua marinha` (marine water). Script 39 writes domain groups as
`pili e fimbrias`, `adesinas e lectinas`, `ancoragem de superficie`, `EPS e biofilme`,
`ligacao a carboidrato (CBM)` and `CONTROLE ribossomal` — and script 40 **branches on
them** (`g.startswith("adesinas")`), while script 41 matches two of them by name.

**File and directory names**, including the ones the scripts write (`familia.domtbl`,
`externos.faa`, `completude_por_genoma.tsv`, `genomas.txt`, `dominios.tsv`, `curados.tsv`).

**Command-line flags**, so the interface documented here keeps working: `--arvore`,
`--pula-decaimento`, `--sem-rede`, `--refaz-externos`, `--guardar-xml`.

Where one of those words is also a printed table header, the data contract wins and the
header stays in Portuguese. Translating any of the four would require regenerating the
intermediates, and the most expensive of those is the `hmmsearch` in script 21.

## Known gaps

- **Script 45 is not in this repository**; the numbering jumps from 44 to 46. The file is
  on the original machine and has not been recovered.
- The hardcoded paths above are **not parameterised**. Doing so is the next step if the
  repository is meant for third-party reproduction rather than for the record.
- The **binary versions** of the external programs are not recorded here, and are still
  placeholders in the manuscript's Methods.

## Data

The genomes are public and come from NCBI, from the accessions listed in the census;
script 02 downloads them. The supplementary tables — the full census, the habitat coding
and the per-genome results — accompany the manuscript.

## Licence and citation

The code is released under the **MIT licence** (`LICENSE`). `CITATION.cff` gives GitHub the
metadata for its "Cite this repository" button; three fields in it are still placeholders —
the ORCID, the repository URL, and the journal and DOI, which can only be filled in on
acceptance.

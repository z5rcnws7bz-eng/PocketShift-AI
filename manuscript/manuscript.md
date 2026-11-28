---
title: "Sequence and apo-structure descriptors for cryptic binding-site prediction in human proteins"
author: "Jace E. Roman"
affiliation: "Temple University"
email: "jace@qevora.dev"
geometry: margin=1in
---

**Jace E. Roman**  
Temple University · Correspondence: `jace@qevora.dev`

# Abstract

**Background.** Ligand-associated conformations can expose binding regions that are difficult to identify in a single apo structure. Protein language model embeddings and structural descriptors may improve residue ranking, but benchmark relatedness and pretraining exposure complicate interpretation.

**Methods.** We compared eight logistic models on a human subset of CryptoBench. Development and test partitions were separated by components based on RCSB 30% sequence clusters, exact sequences, UniProt accessions, and co-occurring annotated chains. The primary comparison was full fusion of frozen ESM-2 embeddings, apo C$\alpha$ geometry, and harmonic network features versus a static model selected on validation. A retrospective follow-up audited structural relatedness using US-align and CATH, then refit all models after enforcing cross-partition separation by both criteria. On the same 34 test chains and 21 validation chains, 64 paired controls compared matched 55-chain training samples that allowed structural relatives of test with nested 72-chain extensions. We repeated the size comparison in an expanded, structurally screened training pool of 67 chains. We evaluated the frozen 67-chain fit on new human apo structures from two external source strata after direct chain and domain screening against all 67 training and 21 validation chains. A second external evaluation added human structural components from CryptoBank and D3PM using the same holo ligand-contact residue-labeling rule while reporting the two source strata separately. UniSave was used to audit historical sequence availability.

**Results.** Across 47 test structures in the original sequence-screened analysis, full fusion achieved 0.329 macro per-protein average precision (AP) versus 0.232 for static geometry. The paired gain was 0.097 AP (95% component-bootstrap interval 0.044 to 0.153). The stricter structural split retained 55 training, 21 validation, and 34 test chains. After refitting, full fusion achieved 0.245 AP versus 0.239 for static geometry, a gain of 0.006 AP (95% interval −0.044 to 0.064). At fixed size, the 55-chain controls increased full-fusion AP by 0.051 on average (95% test-component interval −0.034 to 0.153). Adding 17 chains in the mixed-pool controls increased it by 0.013 (0.007 to 0.018). In the expanded screened pool, increasing from 55 to 64 chains raised AP by 0.0068 (0.0030 to 0.0118). The full 67-chain fit and original filtered 55-chain fit both rounded to 0.245 AP. On seven external Set A chains, frozen full fusion achieved 0.183 AP versus 0.226 for static geometry, a difference of −0.044 (95% component interval −0.068 to 0.083). The two external cryo-EM chains formed one component. Twenty additional external components yielded a paired gain of 0.007 AP in CryptoBank (12 chains, 95% interval −0.057 to 0.068) and −0.002 AP in D3PM (eight chains, −0.055 to 0.054).

**Conclusions.** The fusion advantage seen in the original split was small and uncertain after structural screening and refitting. Increasing training size within the screened pool modestly improved mean AP across nested draws. The full screened pool performed similarly to the original 55-chain reference, indicating sensitivity to which chains were included. The external evaluation did not establish a fusion advantage. ESM-2 checkpoint membership remains unresolved.

# Introduction

A protein can adopt multiple conformations, and ligand binding can stabilize a state in which a binding region is accessible. A static apo structure may therefore offer limited information about a cryptic site. PocketMiner demonstrated that a graph model can learn cryptic-site predictions from simulation-derived supervision and make predictions from a single structure. CryptoBench provides paired experimental structures and an annotation strategy for evaluating those predictions. Its method-specific evaluation subsets also illustrate why comparative models should be tested on the same proteins and labels. [1, 2]

Sequence embeddings may complement apo geometry. CryptoBench includes a protein language model comparator. UniPocket uses frozen embeddings for general ligand-binding and cryptic-site prediction, and Seq2Pocket examines spatially consistent predictions based on sequence representations. The contribution tested here is the incremental value of predefined feature groups on the same human apo structures, together with an audit of the remaining dependencies between benchmark partitions. [1, 3, 4]

BACE1 provides an Alzheimer-associated example with experimentally resolved apo and inhibitor-bound structures. Conformational changes in the BACE1 active-site region and a BACE1 cryptic pocket have been investigated previously. Clinical studies of BACE inhibition illustrate the distance between evidence at the molecular level and benefit to patients. We use BACE1 to demonstrate structural mapping and describe two deposits. We evaluate model performance separately in the human benchmark cohort. [5–7]

We asked whether combining sequence embeddings, apo geometry, and harmonic network features improves residue ranking over a development-selected static comparator. Secondary questions concerned the incremental contribution of the feature blocks, the out-of-sample Brier error after validation calibration, and possible residual structural and historical-sequence overlap.

# Methods

## Benchmark and cohort

We used the official CryptoBench annotation and fold files [1], with pinned SHA-256 digests. The original annotation links apo entries and chains to holo-associated residue selections. For the audit we preserved the official folds and expanded multi-chain annotation labels against deposited author-chain records. We mapped the chains to polymer entities and a dated RCSB 30% sequence-cluster snapshot. This resource defines an operational sequence-family grouping. It does not assign evolutionary relationships to all structural domains. [8]

The modeling cohort consisted of entries with one annotated apo chain, one matching human UniProt accession, a mapped sequence cluster, and 40–700 standard amino acids in the deposited construct. BACE1 was reserved for the separate structural comparison. Family components linked chains by RCSB cluster, exact deposited sequence, shared UniProt accession, or co-occurrence in the same annotated apo entry. We formed these components across the source data before selecting eligible human chains. The holdout retained eligible official test entries. Development entries in any component present in official test were removed. Validation used eligible entries in the original train-0 fold. Training used eligible entries from the other development folds after removing validation components. [16]

![Study workflow and model design](figures/study_design.png)

**Figure 1.** Executed PocketShift workflow. The original experiment screened sequence families. After auditing its frozen holdout, the follow-up redefined the cohort, refit the same model specifications, and ran repeated size controls with the validation and test chains fixed.

## Coordinate mapping and study outcome

We used model 1 of each deposited apo chain. An observed C$\alpha$ atom was retained when its polymer position and residue identity agreed with the deposited construct and its author residue identifier was unambiguous. Alternate locations were resolved by highest occupancy with a deterministic tie-break. Author identifiers retained insertion codes.

An observed residue was positive if it appeared in the union of upstream apo pocket selections for that chain. Other observed residues served as comparison labels. Some may be involved in unannotated binding sites. The outcome describes recovery of curated positives under the benchmark annotation procedure. Holo structures and labels contributed only to the upstream definition of the outcome. The predictors used sequence and apo coordinates. Development labels were staged separately for fitting. Holdout scores were written and hashed before the test labels were mapped for evaluation. [1, 16, 17]

## Features and model fitting

The residue-identity baseline used one-hot amino-acid features. The sequence block used the frozen six-layer, eight-million-parameter ESM-2 checkpoint esm2_t6_8M_UR50D, pinned to its distributed revision. It returned 320 features for each deposited sequence position. Embeddings were matched to observed apo residues by deposited sequence position. [9, 10]

The static block used C$\alpha$ contact counts at 6, 8, 10, 12, and 16 Å, distance to the chain centroid, the nearest nonlocal C$\alpha$ distance, and the mean of the five nearest nonlocal C$\alpha$ distances. Nonlocal neighbors were separated by more than three construct positions. The contact-count comparator used the first five features. For harmonic features, we formed C$\alpha$ contact graphs at 8 and 12 Å and diagonalized their Laplacians. At each cutoff we retained the inverse-eigenvalue-weighted squared contribution of all positive modes, the contribution of the ten lowest positive modes, and the mean contribution of neighboring residues. These are harmonic descriptors of one observed apo coordinate set. No experimental ensemble, simulated trajectory, or pocket-opening population was estimated. [11]

Eight standardized L2-regularized logistic models used fixed inverse regularization C = 0.1 and unweighted training residues. Feature combinations were residue identity, ESM-2, contact counts, static geometry, harmonic networks, ESM-2 plus static geometry, static geometry plus harmonic networks, and full fusion. The model with higher validation macro AP among the two static candidates served as the primary comparator. We fit a separate logistic calibration transform on validation decision scores for each model. AP was computed on raw model rankings, and Brier error was computed on raw and calibrated probabilities. [16]

## Metrics and uncertainty

We computed non-interpolated AP separately for each structure with at least one mapped positive and one comparison residue. Each evaluable structure contributed equally to macro AP. Under a constant score, its AP is the fraction of observed positive residues. For probability error we computed residue-weighted Brier score. The reliability diagram used ten equal-width probability bins.

The primary effect was the paired mean per-protein AP change between full fusion and the selected static comparator. The 95% percentile interval resampled entire held-out sequence-family components 2,000 times. Three secondary contrasts tested adding ESM-2 to static and harmonic features, adding static geometry to ESM-2, and adding harmonic features to ESM-2 plus static geometry. Secondary inference used 2,000 two-sided family-level sign-flip draws with Holm adjustment. The seed was 20261128. The notebook workflow fixed the comparison and generated a lock before test outcomes were evaluated. [16, 17]

The four-panel performance figure also shows pooled residue precision–recall and selective Brier error after calibration. The precision–recall curves weight residues in the pooled test set. For selective Brier error, we retained residues in decreasing order of the absolute difference between the calibrated probability and 0.5, kept tied scores together, and displayed coverage from 5% to 100%. These are descriptive plots of frozen predictions. The pooled metric differs from the prespecified macro per-protein endpoint.

## Retrospective structural and pretraining audits

We compared every held-out apo chain with every training and validation chain using pinned US-align source and the same observed C$\alpha$ atoms used in preprocessing. A whole-chain similarity flag required both length-normalized TM-scores to be at least 0.50. We independently checked PDBe mappings to CATH homologous superfamilies. A domain assignment had to match the deposited author and label chain identifiers and overlap at least one observed position. The same complete CATH code in a held-out and development chain was a domain-homology flag. An unassigned chain has unknown CATH status. This design distinguishes global topology similarity from annotated domain-level homology. [12, 13, 18]

The ESM-2 model release documents UniRef 2021_04 as its source, and the model authors confirmed the release. The training procedure sampled sequences from clustered UniRef data. We queried UniSave for the historical UniProtKB canonical sequence of each held-out target in the corresponding release. We measured exact identity of the complete construct, exact contiguous occurrence in the canonical sequence, and a close local alignment using BLOSUM62 and gap penalties of −11 for opening and −1 for extension. Close alignment required at least 95% identity across aligned residue pairs and at least 90% construct coverage. We used historical availability as evidence of possible pretraining exposure. The sources examined did not provide per-checkpoint sample membership. Historical UniProtKB records alone cannot establish whether a sequence or its close homolog was presented during training. [9, 10, 14, 18]

## Structural-family-screened holdout and model refit

We defined a stricter retrospective split using the same candidate human chains, original fold roles, cached apo features, and annotation outcome. We required CATH assignments covering at least 70% of each chain’s observed C$\alpha$ positions. Across eligible chains, we connected any pair with the same original sequence-family component, any shared CATH homologous superfamily, or both length-normalized US-align TM-scores at least 0.50. The pair table reused the available original alignments and added US-align comparisons within and among the original folds. We took connected components before any partition pruning, so links through discarded chains could still influence assignment. [12, 13, 20]

We kept eligible original test chains, removed their components from development, then kept the remaining original validation chains and removed their components from training. No chain moved to another split. We verified the absence of all three relation types across the retained partitions. Membership used structural and accession information. Test outcomes had been analyzed in the original experiment, so the result is a retrospective sensitivity analysis. [20]

We refit all eight model specifications, with fresh standardization, logistic coefficients, and calibration on the stricter development data. We reselected the static comparator on validation, hashed predictions before mapping outcomes for this rerun, and recomputed intervals using the stricter connected components. We also extracted the original frozen models’ AP on the same retained test proteins. That matched descriptive comparison holds test membership constant while both the size and composition of development change. [20]

## Repeated training-size controls

We fixed the stricter holdout’s 34 test and 21 validation chains. The control training pool contained the 55 filtered training chains plus 33 CATH-eligible chains originally removed because their connected components contained a test chain. Training chains in components assigned to the fixed validation set remained excluded. This diagnostic comparison deliberately permits test relatives in the control training pool. [21]

We drew 64 distinct 55-chain training sets, preserving original source-fold counts and matching mean observed C$\alpha$ count within 5% of the filtered set. Each draw had a nested 72-chain extension, with approximately proportional source-fold counts and the same length tolerance. The fraction of test-linked training chains was matched within three percentage points between paired sizes. This design preserves the smaller sample and approximately matches the composition of test linkage while increasing sample size. We separately fit the full 88-chain pool with the same validation and test cohorts. [21]

We refit all eight models for every arm and fixed static geometry as the comparator for the contrasts. The original regularization, score processing, and calibration procedure were used throughout. Fit and score digests were recorded before this replay extracted test labels. We report average AP and the central 95% range across training draws. For paired effects, we first averaged per-chain differences across draws and then resampled the 28 stricter test components. These intervals incorporate variation across test components conditional on the realized training draws. They differ from the empirical range across resampled training sets. [21]

## Expanded training pool with structural screening

To assess size effects with test relatives excluded under the same rules, we searched original CryptoBench development entries omitted because annotations referred to multiple apo chains. Candidates met the original human accession and construct eligibility criteria. Each new apo entry contributed one modeled chain, chosen by CATH coverage fraction and observed chain length, with a deterministic chain-identifier tie-break. We retained candidates with at least 70% CATH coverage and projected upstream positive residue identifiers onto the selected author chain. Each representative had both observed positive and comparison residues. Model features were computed for that chain alone. [22]

We combined the eligible representatives with the original structural graph. New pairs were aligned with the same US-align revision and compared under the original both-normalization TM-score cutoff of 0.50. We linked chains through their original sequence-family components, mapped CATH homologous superfamilies, or above-threshold alignments, then reserved the components of the fixed test and validation chains. We screened all retained cross-partition pairs against the same three rules. [12, 13, 22]

We refit the eight model specifications across 64 nested draws of 55 and 64 chains from the expanded filtered pool. Source fold and original versus added entry defined the sampling strata. Counts were approximately proportional to the expanded pool, and mean observed residue counts were within 5% of the expanded-pool mean. Both the original filtered 55-chain model and the full expanded pool were fitted as reference arms, with the same 21 validation and 34 test chains throughout. We froze predictions before remapping test outcomes for this replay and used the same per-protein AP and paired test-component bootstrap as for the earlier size controls. [22]

## External human cohort and frozen-model evaluation

We sourced candidate apo–holo records from Set A and the separately curated cryo-EM Sets B+C of the ACF study. We required a single human UniProt accession, study construct eligibility, usable apo C$\alpha$ coordinates, and an RCSB 30% sequence cluster. We excluded previously used PocketShift apo entries and UniProt accessions, including those of the original internal test set. Source receptor and residue annotation files were deferred until predictions were locked. [8, 23, 24]

Initial screening required at least 70% PDBe CATH coverage of the external chains and yielded an empty cohort. Before reviewing predictions or source outcomes, we amended the screen to use direct alignment to every development chain and every mapped development CATH domain with at least 20 observed C$\alpha$ positions. We excluded candidate components linked to development by exact sequence, UniProt accession, a sequence cluster, a mapped CATH superfamily where available, a whole-chain US-align TM-score of at least 0.50 normalized by the shorter chain, or a candidate-to-domain TM-score of at least 0.50 normalized by the development domain. For equal-length chains we used the larger normalized score. The graph included links among eligible candidates so that indirect development links also triggered exclusion. [12, 13, 24]

The 67-chain analysis archived hashes of the fitted parameters and the original 34-chain predictions. We recovered the eight fits from the same 67 training chains and their 21 validation chains, required exact equality to both archived hashes, and applied the recovered parameters and calibration maps to external apo features. We froze predictions before retrieving the source receptor and labels. We evaluated the intersection of observed residues with unambiguous author numbers and matching amino-acid identities. Each source stratum retained its published computational labels. We report macro per-protein AP by stratum and a paired component-bootstrap interval for strata with more than one eligible structural component. [22–24]

## Expanded external human cohort

Candidates came from the CryptoBank experimental pair release and the D3PM ligand-free/ligand-bound table. We required distinct experimental apo and holo deposits, resolved human chain identities with the same single UniProt accession, eligible constructs, and a pinned RCSB 30% sequence cluster. CryptoBank pairs required a positive source classification, selected score of at least 0.50, identical constructs and no source-reported nonpolymer entity in the apo deposit. D3PM pairs required a source pocket RMSD of at least 1.0 Å and a holo pocket volume at least 20% larger than the apo volume. Before alignment, we chose at most one candidate per accession and apo deposit, giving CryptoBank priority for cross-source duplicates. [25–27]

We reused the earlier sequence, CATH, shorter-chain and development-domain screens. The graph included the 67 training chains, 21 validation chains, nine earlier external chains, and all eligible new candidates. Candidate components connected to any reference chain were excluded, and one representative per surviving component was locked before prediction. We verified the archived parameter and original-test prediction hashes again and froze new apo-only scores before evaluating either residue endpoint. [22, 24, 27]

Both CryptoBank and D3PM used the same residue-labeling rules. Positives were residues with a heavy atom within 5 Å of the specified holo ligand, projected onto corresponding observed apo residues. Both strata required an unambiguous sequence alignment, adequate contact mapping, and no contact by the same ligand at the apo site. Each evaluable chain had at least three mapped positives and a comparison residue. We calculated macro AP and paired 95% component-bootstrap intervals separately for the two source strata. [25–27]

## Alzheimer-associated structures and implementation

We aligned model 1 of human BACE1 chain A from apo 3TPJ and inhibitor-bound 3TPP. We matched observed C$\alpha$ atoms by deposited construct position, validated author numbering, and used a proper-rotation least-squares fit. The study also checked the deposited context of GSK3B 1Q5K and CDK5 1H4L. The former is inhibitor-bound and the latter contains the p25 partner. APOE, TREM2, and MAPT remain candidate targets for separate review of isoform, assembly, construct, or disorder. [5, 15, 19]

Computations ran on an Apple Silicon system using Python 3.11. The repository provides versions, source and workflow hashes, and an executable notebook sequence. The structural audit pins the US-align source revision and records hashes of the PDBe and UniSave inputs for each chain. [16–19]

# Results

## Dataset and partition audit

The official dataset had 1,107 apo structures and 1,281 annotated author chains. All chains mapped to polymer entities. Two lacked an RCSB 30% sequence-cluster assignment. Among the 1,069 distinct observed clusters, 14 crossed official folds and three crossed the original development–test boundary. The derived human cohort contained 156 training, 59 validation, and 47 held-out structures. Its 46 test family components were disjoint from development under the stated sequence-family rule. The 47 evaluable test structures contributed 13,398 observed residues, including 945 mapped positive annotations. Five annotated positive identifiers lacked a matched observed position. [16, 17]

## Held-out ranking and probability error

Static geometry was selected on validation (macro AP 0.182 versus 0.147 for contact counts). Full fusion achieved a held-out macro AP of 0.329 versus 0.232 for static geometry. The paired gain was 0.097 AP (95% interval 0.044 to 0.153). ESM-2 alone achieved 0.293 and ESM-2 plus static geometry achieved 0.322. The held-out constant-score reference was 0.088. [17]

| Model | Validation macro AP | Held-out macro AP |
|---|---:|---:|
| Residue identity | 0.110 | 0.137 |
| ESM-2 | 0.236 | 0.293 |
| Static contact counts | 0.147 | 0.184 |
| Static geometry | 0.182 | 0.232 |
| Harmonic network | 0.116 | 0.136 |
| ESM-2 plus static geometry | 0.271 | 0.322 |
| Static geometry plus harmonic network | 0.190 | 0.236 |
| Full fusion | 0.270 | 0.329 |

Table 1. Macro per-protein AP for all fitted models, rounded to three decimals.

Adding ESM-2 to static and harmonic features increased AP by 0.092 (95% interval 0.040 to 0.148, Holm-adjusted p = 0.0045). Adding static geometry to ESM-2 increased AP by 0.029 (95% interval 0.011 to 0.049, adjusted p = 0.0110). Adding the harmonic block to ESM-2 plus static geometry increased AP by 0.006 (95% interval −0.002 to 0.015, adjusted p = 0.188). [17]

Full-model Brier error increased from 0.05692 to 0.05724 after validation calibration. Static-geometry error increased from 0.06197 to 0.06212. The full model had lower average probability error than static geometry in the holdout, but calibration increased this error for both models. Reliability estimates in sparsely populated higher-score bins warrant caution. [17]

![Held-out precision–recall, ablations, reliability and selective error](figures/heldout_panels.png)

**Figure 2.** Held-out performance from frozen residue scores. A, pooled precision–recall. B, paired ablation effects with 95% family-bootstrap intervals. C, calibrated reliability with markers sized by residue count. D, selective calibrated Brier error at different levels of retained coverage.

## Structural homology and historical sequence exposure

US-align compared 10,105 pairs. In 256 pairs the minimum of the two normalized TM-scores was at least 0.50, involving 22 of 47 held-out chains. CATH assignments covered 35 held-out and 149 of 215 development chains. Nineteen held-out chains shared a CATH homologous superfamily with at least one development chain. Fifteen had both audit flags and 26 had either flag. Residual relatedness therefore remained after filtering on the sequence-family rule. [18]

With the original predictions unchanged, the 26 chains with either flag had descriptive macro AP of 0.416 for full fusion and 0.272 for static geometry. The 14 with a CATH mapping and neither flag had corresponding AP of 0.205 and 0.166. Seven others had neither observed flag and lacked a CATH mapping. This post hoc partition is small and may differ in label prevalence, structure coverage, or prediction difficulty. The subgroup comparison cannot estimate the causal impact of relatedness or establish performance on novel folds. [18]

All 47 held-out targets had a historical canonical entry in UniProtKB release 2021_04. Two deposited constructs exactly matched the complete historical canonical sequence, and eleven occurred as exact contiguous sequences, including those two. Forty-six met the close-alignment threshold. These observations support likely availability of related sequences in the source era, even for many engineered or truncated constructs. They leave checkpoint-specific pretraining membership unresolved. [18]

![Structural and historical sequence audit](figures/overlap_audit.png)

**Figure 3.** A, mutually exclusive structural audit categories. B, overlapping historical sequence evidence categories. An exact full match also counts as a contiguous match. The historical comparison does not assign ESM-2 training membership.

## Stricter structural holdout

Of the 262 original candidates, 178 met CATH coverage eligibility and entered the structural graph. We assessed all 15,753 unordered pairs among those chains. The retained partitions contained 55 training, 21 validation, and 34 test chains, from 41, 16, and 28 connected components, respectively. The 3,739 retained cross-partition pairs had zero shared sequence-family components, zero shared mapped CATH homologous superfamilies, and zero pairs reaching the bidirectional TM-score cutoff. The 34 evaluable test chains contributed 8,467 observed residues with 702 mapped positives. The constant-score reference was 0.095 macro AP. [20]

Static geometry was again selected on validation (0.194 versus 0.177 macro AP for contact counts). On the stricter holdout, full fusion achieved 0.245 and static geometry 0.239. The paired difference was 0.006 AP (95% component-bootstrap interval −0.044 to 0.064). The highest observed AP was 0.249 for static geometry plus harmonic features. ESM-2 alone scored 0.206, and ESM-2 plus static geometry scored 0.237. Adding geometry to ESM-2 gave a gain of 0.031 AP (95% interval 0.012 to 0.053, Holm-adjusted p = 0.0195). Adding ESM-2 to static and harmonic features gave −0.004 (95% interval −0.049 to 0.051), while adding harmonics to ESM-2 plus geometry gave 0.008 (95% interval −0.004 to 0.021). [20]

On these same 34 test chains, the original frozen models scored 0.334 for full fusion and 0.232 for static geometry. Restricting evaluation to the retained test chains therefore left the original fitted advantage visible. The smaller gain appeared with the stricter refit, which also changed development size and composition. For the refit, calibration reduced full-model Brier error from 0.07965 to 0.07389. Static geometry changed from 0.07227 to 0.07293 and had lower error after calibration. [20]

![Structural holdout design, AP and calibration](figures/strict_holdout.png)

**Figure 4.** Follow-up results. A, chain counts before and after structural filtering. B, original and refit model AP on the same 34 retained test chains. C, full-fusion gain over static geometry for each experiment, with 95% component-bootstrap intervals. D, raw and validation-calibrated Brier error in the stricter holdout.

## Size-matched controls on the fixed test chains

The 55-chain control draws averaged 13,967 observed training residues versus 14,031 for the filtered 55-chain fit. These controls contained 17–22 test-linked training chains each, and their nested 72-chain extensions contained 22–28. Static geometry remained the validation-selected comparator in all 130 fits. Table 2 summarizes mean AP. For full fusion, the central range across 55-chain draws was 0.278–0.309 and across 72-chain draws was 0.297–0.317. [21]

| Training arm | Full-fusion macro AP | Static-geometry macro AP | Fusion gain |
|---|---:|---:|---:|
| Filtered, 55 chains | 0.245 | 0.239 | 0.006 |
| Matched controls, 55 chains | 0.296 | 0.234 | 0.062 |
| Nested extensions, 72 chains | 0.309 | 0.234 | 0.075 |
| Full eligible pool, 88 chains | 0.318 | 0.234 | 0.084 |

Table 2. Held-out AP on the same 34 chains for full fusion and static geometry. The control rows average 64 training draws.

At 55 chains, allowing test-linked training components was associated with **+0.051** full-fusion AP relative to the filtered fit (95% test-component interval −0.034 to 0.153). Static geometry changed by −0.005 (−0.017 to 0.006), and the fusion-minus-static gap changed by +0.056 (−0.024 to 0.149). The paired addition of 17 chains increased full-fusion AP by **+0.013** (0.007 to 0.018) and the fusion gap by +0.013 (0.008 to 0.017). Static geometry changed by less than 0.001. [21]

![Full-fusion performance and paired effects from the training-size controls](figures/size_matched_controls.png)

**Figure 5.** A, full-fusion AP across training arms. B, AP difference between full fusion and static geometry. Small markers represent individual draws and diamonds mark the draw means or single reference fits. C, paired contrasts with 95% test-component bootstrap intervals. D, test-linked training fractions within paired draws.

## Size controls with the expanded structurally screened pool

We screened 54 candidate chains across 27 additional apo entries. Sixteen representatives passed the coverage and training-label checks. After 2,968 additional structural comparisons, 12 were retained. The expanded pool comprised 67 training chains across 49 connected components, with all 55 original filtered training chains retained. The 21 validation and 34 test chains were identical to the previous analysis. Among 4,399 retained cross-partition pairs, we observed zero shared sequence-family components, zero shared mapped CATH superfamilies, and zero pairs above the whole-chain similarity threshold. [22]

Each 55-chain draw included nine added entries, and each nested 64-chain draw included twelve. Full-fusion AP averaged 0.2358 at 55 chains and 0.2426 at 64. The paired gain was **0.0068 AP** (95% test-component interval 0.0030 to 0.0118). The empirical 95% range across paired training draws was −0.0042 to 0.0170. The fusion-minus-static gap increased by 0.0074 (component interval 0.0035 to 0.0125), while static geometry changed by less than 0.001 on average. [22]

At fixed size, the expanded-pool 55-chain samples averaged 0.0092 AP below the original filtered 55-chain fit (component interval −0.0170 to −0.0019). The full 67-chain model scored 0.2446, close to the original 55-chain reference of 0.2450. The nested size comparison and the comparison to the original fit therefore answer different questions. [22]

![Expanded training-pool screening and paired size contrasts](figures/expanded_pool_controls.png)

**Figure 6.** A, additional apo entries passing training selection. B, full-fusion AP on the same 34 test chains. C, paired full-fusion contrasts with 95% test-component intervals. D, full-fusion AP minus static-geometry AP. Small markers represent training draws. Diamonds mark draw means or single reference fits.

## External human evaluation of the frozen 67-chain fit

Of 57 Set A and 45 scorable Sets B+C source entries, 15 Set A and eight Sets B+C human chains met metadata and structure eligibility before the direct alignment screen. Nine passed the amended screen. The nine chains yielded 792 comparisons with whole development chains and 1,161 comparisons with 129 annotated development domains, with zero detected cross-partition links. The seven Set A chains occupied three structural components. Both cryo-EM chains occupied a single component. On the intersected receptor universe, 1,963 Set A residues contained 147 positives, and 778 Sets B+C residues contained 27 positives. All 174 source positives mapped. [23, 24]

On Set A, full fusion achieved **0.183 AP** and static geometry achieved **0.226 AP**. The paired difference was **−0.044 AP** (descriptive 95% component-bootstrap interval −0.068 to 0.083). Static geometry with harmonic features had the highest observed mean AP (0.228). On Sets B+C, full fusion achieved **0.065 AP** and static geometry **0.049 AP**, a difference of **0.016 AP**. One component supported only a descriptive contrast. The two strata were analyzed separately. [24]

![External human cohort screening and frozen-model results](figures/external_human_cohort.png)

**Figure 7.** A, screening attrition by source. B, macro per-protein AP for the eight frozen fits by source. C, individual chain differences and source-level mean differences between full fusion and static geometry. Whiskers show the descriptive 95% component interval for Set A. D, highest TM-score to a development domain for each retained chain, normalized by the development domain length. The dashed line marks the 0.50 exclusion threshold.

## Expanded external human evaluation

From 89 metadata-eligible chains, 26 passed structural screening. One representative per component gave 25 chains with members spanning 25 structural components. We detected zero links to development across 2,200 whole-chain and 3,225 mapped domain comparisons, and zero links in 225 whole-chain comparisons with the first external cohort. Twenty representatives had evaluable outcomes, increasing the external evidence from nine chains in four components to 29 chains in 24 components across sources. One CryptoBank and four D3PM representatives failed outcome mapping. [27]

CryptoBank included 12 chains with 163 positives among 2,645 evaluated residues. Full fusion achieved **0.181 AP** versus **0.175** for static geometry, a difference of **+0.007 AP** (95% component-bootstrap interval −0.057 to 0.068). D3PM included eight chains with 124 positives among 1,529 evaluated residues. Full fusion achieved **0.275 AP** versus **0.277**, a difference of **−0.002 AP** (95% interval −0.055 to 0.054). In a pooled sensitivity check across all 20 components under the unified 5 Å holo ligand-contact rule (4,174 evaluated residues, 287 positives), full fusion scored **0.219 AP** versus **0.215** for static geometry, a paired difference of **+0.003 AP** (95% component-bootstrap interval −0.039 to +0.046). [27]

| Source stratum | Chains (components) | Residues (positives) | Baseline AP | Static geometry AP | Full fusion AP | Full − static (95% CI) | Top model (AP) |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| CryptoBank | 12 (12) | 2,645 (163) | 0.070 | 0.175 | 0.181 | +0.007 (−0.057 to +0.068) | ESM-2 + static (0.208) |
| D3PM | 8 (8) | 1,529 (124) | 0.108 | 0.277 | 0.275 | −0.002 (−0.055 to +0.054) | Static + network (0.317) |
| Combined sensitivity | 20 (20) | 4,174 (287) | 0.085 | 0.215 | 0.219 | +0.003 (−0.039 to +0.046) | — |

![Expanded external human cohort and frozen model comparisons](figures/expanded_external_human.png)

**Figure 8.** A, candidate attrition by external source. B, macro per-chain AP by frozen fit. C, chain-level paired differences and means with 95% component-bootstrap intervals. D, the closest mapped development domain for each locked representative, measured by the domain-normalized TM-score.

## Exploratory human BACE1 comparison

Both entries report an engineered BACE1 construct with K75A and E77A mutations. The apo and bound entries retained 377 and 375 observed C$\alpha$ atoms, respectively. Superposition of 375 matched atoms gave a global RMSD of 0.421 Å. The maximum matched displacement was 3.650 Å at author residue Ser10. The comparison demonstrates a reproducible mapping and quantifies structural differences between the deposits. It does not identify a cryptic pocket. GSK3B and CDK5 remained structure-catalog cases. [5, 15, 19]

![BACE1 coordinate comparison](figures/bace1_coordinates.png)

**Figure 9.** Deposited BACE1 structures 3TPJ and 3TPP. A, matched C$\alpha$ traces projected onto the first two apo principal axes after superposition. B, matched-residue displacement. Gaps indicate missing correspondences.

# Discussion

Full fusion improved residue ranking in the original sequence-screened analysis. Under the stricter partition and refit, its gain over static geometry was smaller and uncertain. The stricter ablation still showed a benefit of adding geometry to ESM-2, while the gain from adding ESM-2 to static and harmonic features was uncertain. The harmonic block was a narrow test of flexibility derived from one apo conformation. Neither analysis resolves whether measured or explicitly sampled structural ensembles would help.

Validation calibration affected the two experiments differently. It modestly worsened full-model Brier error in the original analysis and reduced it in the stricter rerun, where the calibrated static geometry model still had lower error. These probabilities target benchmark annotations and depend on their prevalence and quality. They cannot be interpreted as physical pocket-opening probabilities.

The original structural audit showed residual global and domain relatedness after sequence-family screening. Filtering on observed CATH superfamilies and bidirectional TM-scores removed those detected cross-partition links in the rerun. The original models' large AP gap persisted when evaluated on exactly the retained 34 test chains. That descriptive contrast supports distinguishing restriction of the test sample from refitting with a different development sample. The stricter split simultaneously removed related examples and reduced training and validation size. The size-matched analysis separated two comparisons on a common test cohort. At equal training size, the controls that admitted structural relatives gave a larger mean shift than adding 17 chains to the mixed training pool. The fixed-size interval crossed zero across test components despite consistently higher full-fusion AP across the observed training draws. Those results are compatible because the empirical training-draw range and test-component interval describe different sources of variation. The nested comparison held the fraction of test-linked training chains approximately constant, so larger sets could add test relatives in absolute terms. The 55-chain filtered fit is a single reference cohort, and the mixed-pool contrast does not identify the effect of structural proximity in isolation. CATH coverage remains partial for some retained chains, and cross-domain similarity outside the adopted thresholds can still go undetected.

The expanded screened pool provides a separate size contrast under the structural exclusions. Nested additions improved average full-fusion AP within that pool, but the 67-chain result was close to the original filtered 55-chain result. This pattern is consistent with variation from training composition as well as size. The 55- and 64-chain strata included different absolute numbers of newly eligible entries, and those entries used projections from multi-chain annotations. The trial therefore concerns size increments from this particular screened source, under this chain-level label policy. The fixed validation and test chains were already used in the earlier analyses, and the structural exclusion cannot resolve unknown ESM-2 exposure.

The independently sourced external assessment provides a check on transfer of the frozen 67-chain models. The Set A point estimate favored static geometry, with substantial uncertainty across three structural components. The two cryo-EM chains offer one component of evidence. Differences in experimental modality, guard-band policy and computational label construction constrain comparisons across the external strata and the internal test set. External chains lacked adequate CATH coverage. Direct alignments addressed similarity to whole development chains and mapped development domains, with residual uncertainty for unannotated development regions and similarities below the adopted threshold. [23, 24]

The two added datasets increased the number of independent structural components under a unified 5 Å holo ligand-contact labeling rule, with paired intervals spanning zero for both strata. CryptoBank ascertainment depends on a structural classifier, while D3PM pairs are selected for expanding apo–holo pockets. Those pair-selection differences motivate source-specific reporting. The samples remain conditional on deposited structure pairs, outcome mapping, and still-detectable relatedness. [25–27]

The UniSave audit distinguishes historical sequence availability from confirmed model exposure. Coverage of the historical human sequences was high, making pretraining novelty an unsupported interpretation of the ESM-2 result. The benchmark evaluates transfer of a frozen representation to residue annotations. Demonstrating generalization to sequences outside ESM-2’s training distribution would require an exact training membership record or a separately justified temporal and homology exclusion design.

The eligible human cohort is small and selected based on deposited structures, resolved residues, and recorded paired conformations. Some unannotated residues may be positives. Single-chain selection excludes cross-chain pocket contexts, and construct filters limit relevance to larger or more disordered systems. Published CryptoBench and related method scores may use other subsets, annotations, or metrics, so the matched internal comparison is the direct evidence here. [1–4]

The BACE1 comparison illustrates good residue mapping practice and provides a bounded Alzheimer-associated application. Clinical experience with BACE inhibition underscores why a structural signal cannot stand in for therapeutic evidence. Disorders involving tau fibrils or lipid-associated APOE pose additional biological questions outside this single-chain benchmark. The study used public data and performed no wet-lab, pharmacological, or clinical validation. [5–7, 15]

# Conclusion

The original human CryptoBench analysis found a 0.097 AP gain for full fusion over static geometry. The stricter structural refit found a 0.006 AP gain with a component-bootstrap interval spanning zero. The mixed-pool controls showed a larger point shift at fixed size than from adding 17 chains, with uncertainty in the fixed-size contrast. Within the expanded screened pool, adding nine chains increased mean AP by 0.0068 across paired draws, while the full 67-chain fit performed similarly to the original 55-chain reference. The training-size estimates remain conditional on the training composition and retrospectively reused internal test chains. The frozen external evaluations included 24 screened structural components across four source strata. The expanded cohorts left the relative transfer performance uncertain.

# Declarations

**Data and code availability.** CryptoBench is archived in OSF and the experimental structures are available through the Protein Data Bank. PocketShift AI provides executed notebooks, input manifests, frozen predictions, per-protein AP, the retrospective audit, the stricter holdout artifacts, per-chain AP for all training-size controls, and external screening and frozen evaluation artifacts. External source records are available through ACF, CryptoBank and D3PM. [1, 16–27]

**Ethics and scope.** The project used public molecular structures, protein sequences, and annotations. It involved no participant recruitment, patient records, or new wet-lab experiments.

**Author contributions and affiliation.** Jace E. Roman (Temple University; `jace@qevora.dev`) conceived the study, directed the analysis, and wrote the manuscript.

**Funding and competing interests.** The author declares no competing interests and no external funding specific to this study.

**AI use.** Automated coding and drafting assistants were used for implementation support, analysis execution, figure preparation, and manuscript editing; the author verified all artifacts and text.

# References

1. Škrhák V, Novotný M, Feidakis CP, Krivák R, Hoksza D. CryptoBench: cryptic protein–ligand binding sites dataset and benchmark. *Bioinformatics*. 2025;41:btae745. [Article](https://doi.org/10.1093/bioinformatics/btae745) · [Dataset](https://doi.org/10.17605/OSF.IO/PZ4A9)
2. Meller A, Ward M, Borowsky J, et al. Predicting locations of cryptic pockets from single protein structures using the PocketMiner graph neural network. *Nat Commun*. 2023;14:1177. [Article](https://doi.org/10.1038/s41467-023-36699-3)
3. Zhao L, Zhai T, Shen L. UniPocket: unified ligand and cryptic pocket prediction from protein language model embeddings. *ACM BCB*. 2026. [Conference paper](https://doi.org/10.1145/3807503.3819482)
4. Škrhák V, Polák P, Novotný M, Hoksza D. Seq2Pocket: augmenting protein language models for spatially consistent binding site prediction. *Bioinformatics*. 2026;42:btag778. [Article](https://doi.org/10.1093/bioinformatics/btag778)
5. Xu YC, Li MJ, Greenblatt H, et al. Flexibility of the flap in the active site of BACE1 as revealed by crystal structures and molecular dynamics simulations. *Acta Crystallogr D Biol Crystallogr*. 2012;68:13–25. [Article](https://doi.org/10.1107/S0907444911047251) · [3TPJ](https://doi.org/10.2210/pdb3TPJ/pdb) · [3TPP](https://doi.org/10.2210/pdb3TPP/pdb)
6. Pont C, Ginex T, Griñán-Ferré C, et al. From virtual screening hits targeting a cryptic pocket in BACE-1 to a nontoxic brain permeable multitarget anti-Alzheimer lead with disease-modifying and cognition-enhancing effects. *Eur J Med Chem*. 2021;225:113779. [Article](https://doi.org/10.1016/j.ejmech.2021.113779)
7. Egan MF, Kost J, Voss T, et al. Randomized trial of verubecestat for prodromal Alzheimer’s disease. *N Engl J Med*. 2019;380:1408–1420. [Article](https://doi.org/10.1056/NEJMoa1812840)
8. RCSB Protein Data Bank. Sequence-based clustering and archive download services. [Documentation](https://www.rcsb.org/docs/grouping-structures/sequence-based-clustering) · [Pinned family excerpt](../data/manifests/rcsb_family_snapshot.json)
9. Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*. 2023;379:1123–1130. [Article](https://doi.org/10.1126/science.ade2574)
10. ESM authors. Checkpoint table and clarification of the UniRef release used for ESM-2. [Model repository](https://github.com/Biohub/esm-archive) · [Release clarification](https://github.com/Biohub/esm-archive/discussions/388) · [UniRef archive](https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2021_04/uniref/)
11. Tama F, Sanejouand YH. Conformational change of proteins arising from normal mode calculations. *Protein Eng*. 2001;14:1–6. [Article](https://doi.org/10.1093/protein/14.1.1)
12. Zhang C, Shine M, Pyle AM, Zhang Y. US-align: universal structure alignments of proteins, nucleic acids, and macromolecular complexes. *Nat Methods*. 2022;19:1109–1115. [Article](https://doi.org/10.1038/s41592-022-01585-1)
13. CATH and PDBe. Homologous-superfamily definitions and domain mappings. [CATH classification](https://www.cathdb.info/wiki/doku/?id=about%3Aintro) · [PDBe mappings](https://www.ebi.ac.uk/training/online/courses/exploring-pdb-entry/pdb-entry-overview/domains/)
14. Leinonen R, Diez FG, Binns D, Fleischmann W, Lopez R, Apweiler R. UniSave: the UniProtKB Sequence/Annotation Version database. *Bioinformatics*. 2006;22:1284–1285. [Article](https://doi.org/10.1093/bioinformatics/btl105)
15. RCSB Protein Data Bank. Experimental human structure records for GSK3B and CDK5. [1Q5K](https://www.rcsb.org/structure/1Q5K) · [1H4L](https://www.rcsb.org/structure/1H4L)
16. PocketShift AI. Human benchmark specification and official family audit. [Protocol](../protocols/human_benchmark_v0.2.md) · [Family audit](../results/study/family_audit.json)
17. PocketShift AI. Frozen held-out model evaluation. [Metrics](../results/study/heldout_metrics.json) · [Per-protein AP](../results/study/per_protein_ap.json) · [Residue mapping](../results/study/test_label_mapping.json)
18. PocketShift AI. Retrospective structural and historical-sequence overlap audit. [Audit](../results/overlap/README.md) · [Summary](../results/overlap/overlap_summary.json)
19. PocketShift AI. Exploratory BACE1 structural pilot. [Structural summary](../results/pilot/bace1_summary.json) · [Source displacement table](../results/pilot/bace1_residue_displacement.csv)
20. PocketShift AI. Stricter structural holdout. [Split specification](../protocols/structural_holdout.md) · [Results and frozen artifacts](../results/strict_holdout/README.md)
21. PocketShift AI. Repeated size-matched controls. [Specification](../protocols/size_matched_controls.md) · [Results](../results/size_controls/README.md) · [Membership and fold budgets](../results/size_controls/membership_plan.json)
22. PocketShift AI. Expanded structurally screened training pool. [Specification](../protocols/expanded_structural_pool.md) · [Screening and repeated control results](../results/expanded_controls/README.md)
23. Yu S, Wu X. Auditable Algebraic Counting Field for Cryptic-Pocket Detection from Apo Structures. arXiv:2610.00988. 2026. [Preprint](https://arxiv.org/abs/2610.00988) · [Pinned external datasets](https://github.com/shaneraphel/geoaudit-cryptobench/tree/b2da11bfbf926861f91bbb8e3328fe4415e9c565/data/external)
24. PocketShift AI. Frozen-model external human evaluation. [Screening and evaluation protocol](../protocols/new_human_cohort.md) · [Results](../results/new_cohort/README.md)
25. Febrer Martinez P, Fröhlking T, Borsatto A, Gervasio FL. CryptoBank: A resource for the identification and prediction of cryptic sites in proteins. *Sci Adv*. 2026;12:eady6364. [Article](https://doi.org/10.1126/sciadv.ady6364) · [Pinned release](https://zenodo.org/records/19099155)
26. Peng C, Zhang X, Xu Z, et al. D3PM: a comprehensive database for protein motions ranging from residue to domain. *BMC Bioinformatics*. 2022;23:70. [Article](https://doi.org/10.1186/s12859-022-04595-0) · [Source table](https://www.d3pharma.com/D3PM/pocket_apo_com.php)
27. PocketShift AI. Expanded external human evaluation. [Protocol](../protocols/expanded_external_human.md) · [Results and audit](../results/expanded_external_human/README.md)

# Five goals for the shared HeLa model

These measurements describe the HeLa example. Use the [human work lists](human-work/) to choose work across cell types.

[Back to the model](../README.md) · [Saved 16-hour pulse](../calibration/hela/unified/README.md) · [Inventory and metabolism](cell.md#the-progress-count)

![Progress on five HeLa goals](hela-progress.svg)

These are commitments for one runnable cell. A check means a mechanism runs in the shared HeLa model and a downstream process uses its result. The bars measure breadth. An effect can be small, and many rates are assumptions. The separate catalogue, standalone pilots and Human-GEM study have their own results.

The first two bars count distinct named genes in the [saved protein cohorts](../calibration/hela/unified/pulse/cohorts.csv.gz). The two samples contain the same 6,036 named genes. Five aggregate groups have no accession and do not count. The RNA machinery handles 6,039 cohorts because it includes those groups and leaves QTRT1 and QTRT2 to their own routes. The remaining bars show our first set of commitments. Each segment stands for one of the goals below. The percentages describe progress through that list.

## Genome and chromatin

Give each named gene a local chromatin state that changes how readily the cell transcribes it. Count a gene once when its own locus or a linked regulatory region affects its transcription request.

The [histone model](../runs/hela/chromatin.py) spends shared metabolites on H3K27 modifications. Its open fraction rose from 25% to 31% in the pulse. The sites have no genomic addresses, so this change earns zero genes. A first step is to connect a changing local state to the existing FOS transcription request and follow its effect through RNA export.

## Transcriptional regulation

Let a change in a particular regulator alter each named gene's transcription. Count each target once, even if several proteins control it. Global resource limits, reference replacement rates and caller-supplied RNA responses do not qualify.

- [x] `FOS` — [ELK1 activity](../runs/hela/induction.py#L177-L194) affects the FOS transcription request. Readout `elk1_activity`.
- [x] `JUNB DUSP1` — [ERK2 activity](../runs/hela/induction.py#L177-L194) acts as a proxy for promoter control. DUSP1 feeds back on active ERK2. Readout `erk2_activity`.
- [x] `ASNS PPP1R15A` — Available ATF4 affects [ASNS](../runs/hela/induction.py#L185-L193) and [PPP1R15A](../runs/hela/stress_translation.py#L210-L214) transcription. Readout `ATF4_chains`.
- [x] `CCND1` — [FOS and JUN cooperate with TCF7L2 and β-catenin](../runs/hela/early_response.py#L111-L127) to change a promoter's output. Readout `early_response_ccnd1_factor`.

[The shared cell](../runs/hela/unified.py#L814-L854) applies these signals before RNA processing and export. The four groups above use five named DNA-binding factors (ELK1, ATF4, FOS, JUN and TCF7L2) and nine protein-to-target inputs if each complex partner, cofactor and ERK2 proxy is counted separately. For scale, [CollecTRI](https://pmc.ncbi.nlm.nih.gov/articles/PMC10639077/) reported 1,186 transcription factors and 43,175 signed links across contexts. A database link alone provides neither a rate law nor evidence of activity in HeLa.

## Signal transduction

Carry information from a stimulus or an internal condition through a molecular intermediate to a process that uses it. Each line counts once regardless of how many reactions or targets it includes.

- [x] [EGF → ERK → ELK1](../runs/hela/induction.py) changes early gene transcription. Readout `erk2_activity`.
- [x] [Nutrients → Rag/Rheb → mTORC1](../runs/hela/mtor.py) change translation initiation through 4E-BP. Readout `mtor_eif4ebp_repressor_u`.
- [x] [Uncharged tRNA → GCN2 → eIF2](../runs/hela/stress_translation.py) changes ribosome loading and preferential ATF4 translation. Readout `isr_atf4_selectivity`.
- [x] [Calcium and energy → eEF2K](../runs/hela/translation_factors.py#L147-L176) change elongation through eEF2 phosphorylation. Readout `eef2_t56p_u`.
- [x] [Iron → IRP binding](../runs/hela/iron_control.py) changes ferritin production and TFRC message lifetime. Readout `iron_control_TFRC_occupied`.
- [ ] Oxygen availability changes HIF stability and downstream transcription without supplied RNA responses.
- [ ] Insulin or IGF signaling through PI3K and AKT changes substrate use or protein synthesis.
- [ ] Wnt regulates β-catenin availability and thereby changes TCF-dependent transcription.
- [ ] NF-κB enters the nucleus and changes transcription in response to a stimulus.
- [ ] A cytokine signal reaches a transcriptional target through JAK and STAT.
- [ ] TGF-β alters transcription through SMAD complexes.
- [ ] Mechanical or density signals act through Hippo and YAP/TAZ on gene expression.
- [ ] Oxidative stress activates an NRF2 response that changes antioxidant supply.
- [ ] ER stress changes XBP1 splicing through IRE1 and alters folding capacity.
- [ ] A cAMP pulse alters transcription through PKA and CREB.

## Cell-cycle control

Let changes in shared molecular state determine when the cell can advance, stop or divide. The current [growth calculation](../runs/hela/expression.py#L469-L478) uses net protein gain. Cyclin production by itself does not move this bar.

- [ ] Cyclin and CDK activity controls commitment to a new cycle.
- [ ] Origin licensing and firing govern entry into DNA synthesis.
- [ ] DNA synthesis spends nucleotides and advances a finite replicated fraction.
- [ ] Replication completion and damage constrain mitotic entry.
- [ ] The spindle checkpoint controls sister chromatid separation.
- [ ] Mitotic exit and cytokinesis partition material and update cell number.

## Nuclear maintenance

Track damage or stalled replication, spend repair capacity and change the remaining burden or a downstream decision. The cell currently [spends NAD through PARP1](../runs/hela/nicotinamide.py#L19-L25) without tracking the lesions that provoke repair.

- [ ] Base excision repair removes damaged bases and restores the DNA strand.
- [ ] Nucleotide excision repair clears bulky lesions and fills the resulting gaps.
- [ ] Mismatch repair corrects replication errors.
- [ ] End joining resolves a finite pool of double-strand breaks.
- [ ] Homologous recombination uses an available template to repair breaks.
- [ ] Fork protection and restart restore DNA synthesis after a stall.

## Updating the bars

Update this page at a shared-model milestone. For either gene goal, put the affected symbols, separated by spaces, in the first code span of a checked line. Group genes that use the same rule. For the other goals, check an existing line when the mechanism reaches its consumer. Name the rule, link its code and put a saved readout in the last code span.

Run `python3 scripts/hela_progress.py --write` from the repository root. It reads this list, the saved cohorts and the [trajectory](../calibration/hela/unified/pulse/trajectory.csv.gz) without importing the model. It checks that targets exist and the cited readouts vary. Those checks establish that the quantities changed. Causal attribution requires tracing the code or comparing matched runs. No separate simulation per item is needed.

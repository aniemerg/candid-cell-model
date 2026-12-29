"""OPR-Q9UF56-Q9UMX1. SCF-FBXL17 tags SUFU for destruction, which
frees GLI1.

PMID 27234298 (Raducu et al. 2016, EMBO J) is the step behind the
signed edge: SCF(Fbxl17) ubiquitylation of Sufu regulates hedgehog
signalling and medulloblastoma development, so the negative effect on
SUFU is ubiquitin-dependent proteolysis rather than inhibition in
place. PMID 31560077 concerns FBXL17 rearrangement in breast cancer
and global O-GlcNAcylation and is not used here.

Coded here: the active SCF-FBXL17 of l05_fbxl17 tags free SUFU of
l07_gli1_sufu with one charged ubiquitin package of l09_fem1a; the
tagged SUFU reaches a shared proteasome through the l09_erad delivery
and l09_turnover processing both the BTB route and this one use, and
leaves as peptide equivalents.

What changes downstream of SUFU: SUFU is what retains GLI1 in the
cytoplasm in l07_gli1_sufu, so lowering it leaves more GLI1 free to
enter the nucleus, occupy its intronic footprint and raise its own
message, and leaves fewer SUFU:GLI1 complexes for the PKA marking of
l09_gli1_pka and the Fused release of l02_stk36_gli1. The ligase is
retained and shared with the BTB mismatch route, so tagging SUFU and
tagging mismatched BTB dimers compete for it.

Assumed: only free SUFU is tagged, not the GLI1-bound form, which the
paper does not separate, so the complex is spared here as a limiting
case; one ubiquitin package per SUFU, as the BTB route assumes; and
the l05_fbxl17 tagging coefficient of 1/(U^2 T) unchanged. GLI1 is not
degraded along with SUFU. Nothing happens without the ligase and SUFU
cohorts, both conditional.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions import l09_turnover as p
from runs.contributions.l05_fbxl17 import ligase
from runs.contributions.l07_gli1_sufu import sufu
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SufuTagging(Component):
    source = (
        "PMID 27234298 SCF(Fbxl17) ubiquitylation of Sufu. Keep the "
        "l05_fbxl17 tagging coefficient of 1/(U\u00b2 T) at unit ligase, "
        "substrate and donor, and one package per substrate. The "
        "ligase is retained. Rates assumed; the paper gives none."
    )
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    tagging = parameter(1 / (U * U * T), nonnegative=True)
    commit = cycle(
        rate=tagging * ligase * substrate * donor,
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, tagged)],
        publish_extent=True,
    )


tagged, occupied, peptides = states = tuple(cell.stock(cytosol, name, U) for name in (
    "tagged_sufu", "proteasome_sufu", "sufu_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    SufuTagging(ligase=ligase, substrate=sufu, donor=donor,
                tagged=tagged).named("l02_fbxl17_sufu_tagging"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l02_deliver_sufu"),
    p.Process(bound=occupied, free=p.free, products=peptides).named("l02_process_sufu"),
)
# Tagged and proteasome-bound states each count one SUFU and its
# ubiquitin package. Vary the ligase at matched SUFU and compare
# retained GLI1, nuclear GLI1 and the BTB mismatch route.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

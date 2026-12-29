"""Pericentrin anchors NEK2A in a low-activity state and delays linker release.

UPB-O95613-P51955 (UniProtKB 2026_04, P51955 SUBUNIT, isoform 1 with
PCNT; region 264-445 of NEK2 holds the contact). The record PMIDs
14978040, 15161910 and 15358203 concern MAD1, NEK11 and ERK2 and do
not test PCNT. The PCNT statement on the entry rests on PMID 20599736
(Matsuo 2010, Biochem Biophys Res Commun 398:217; cell line not named
in the abstract). Kendrin, now PCNT, associates with Nek2A, and the
associated kinase has considerably low activity. The Nek2A-binding
region of kendrin inhibits Nek2A in vitro in a dose-dependent manner,
and its ectopic expression lowers the number of cells with split
centrosomes in late G2. The authors conclude that kendrin anchors
Nek2A and suppresses its kinase activity at centrosomes.

Consequence followed here. An open core PCNT site of l01_pcnt_cep131
reversibly holds one active NEK2 of l07_nek2. Held NEK2 is silent,
the limiting case of the low activity reported, so less kinase is
left for the LRRC45, CEP250, rootletin, centlein, CCDC102B and GAS2L1
release steps and for HEC1 marking. More PCNT sites therefore delay
centrosome linker release, the direction measured. A PCNT site that
holds NEK2 is not open for CEP290, CEP215, Kizuna or CEP192, as the
other site uses already exclude each other. That exclusivity is
assumed. The contact region on PCNT is not mapped against them.

Reconcile locations: nuclear is listed for NEK2 isoform 1, PCNT is
centrosomal. The active NEK2A cohort already used at the centrosome
linker is the form bound. The cell cycle context is late G2. PCNT
hepatocyte copies (8.6e3, PMID 35579278 EV2 Table 3 row 2867) are
whole-cell from a mostly non-dividing tissue and set no U here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcnt_cep131 import site
from runs.contributions.l07_nek2 import nek2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnchoredRestraint(Component):
    source = (
        "PMID 20599736, direction only. No affinity or residual "
        "activity is reported in the abstract. Assumed: one NEK2 per "
        "PCNT site, 1/(U T) capture and 2 T residence as for the "
        "other core PCNT contacts, and zero activity while held. "
        "Held NEK2 is outside the free-kinase loss owned by l07_nek2 "
        "until released, which lengthens its life at most by the "
        "residence. Replace with a measured inhibition constant."
    )
    anchor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=binding * anchor * kinase,
                 per_cycle=[move(1, anchor, held), spend(1, kinase)], publish_extent=True)
    free = cycle(rate=off * held, per_cycle=[move(1, held, anchor), form(1, kinase)])


held = cell.stock(cytosol, "core_pcnt_nek2", U)
# Core PCNT sites keep the policy in l01_kiz and active NEK2 the one in
# l12_lrrc45. The held state is drawn by this component alone.
parts: tuple[Component, ...] = (
    AnchoredRestraint(anchor=site, kinase=nek2, held=held).named("l12b_pcnt_nek2_restraint"),
)
# Compare LRRC45 and CEP250 release and HEC1 marking at equal NEK2 as
# core PCNT sites vary. Count held in the PCNT and NEK2 totals. No ATP
# is used and nothing forms without PCNT sites, which are absent by default.
start: dict[Stock, Quantity] = {held: 0 * U}

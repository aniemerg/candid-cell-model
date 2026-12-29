"""R-HSA-9818495. DPPA3 carries UHRF1 out of the nucleus.

Measured, and in which species. Du 2019 (PMID 31018966, JBC;
Stella overexpressed in somatic cells, with biochemical interaction
assays, isothermal titration calorimetry, immunostaining and live
cell imaging with FRAP) shows Stella, the DPPA3 product, sequesters
nuclear UHRF1, the RING-type E3 ligase that DNMT1-mediated DNA
methylation depends on, and triggers global demethylation. The
mechanism has two layers. Stella binds directly to the plant
homeodomain of UHRF1 and competes with the interaction between
UHRF1 and the histone H3 tail, so bound UHRF1 cannot sit on
chromatin and moves faster in the nucleus. Separately, the complex
leaves for the cytoplasm. A Stella mutant with no nuclear export
activity still caused global demethylation, so the chromatin layer
is sufficient on its own, while mutants that do not bind UHRF1 fail
altogether. That work is mouse Stella in somatic cells. The human
reference Reactome carries for this event, Mazid 2022 (PMID
35314832, Nature), is the eight-cell embryo-like stage paper and
reports the context rather than the mechanism, so the mechanism here
is borrowed across species and the context is borrowed from it.

Not measured here: any rate, the stoichiometry of the complex, which
exportin carries it, and how much of the human effect is the
chromatin layer rather than the export.

What is new. The cell runs the whole UHRF1 arm of maintenance
methylation and nothing opposed it. l09_uhrf1 owns active nuclear
UHRF1, with its supply, loss and policy, and the H3 K18 and K23 tail
it ubiquitinates before DNMT1 docks on the doubly marked tail;
l04_uhrf1_hemi has it reading hemimethylated CpG through the SRA
domain; l07_dnmt1 and l07_dnmt1_sumo carry the methyltransferase it
recruits; l07_kat6a and l07_kat6b compete for the same H3 tail.
This change adds the opposing arm. One DPPA3 takes one active UHRF1
into a nuclear pair, which is by itself the chromatin layer, since a
paired UHRF1 is a separate pool and so reaches neither the H3 tail
nor hemimethylated CpG. The pair is then exported on the shared
XPO1 and Ran-GTP route of l08_cby1, stripped at RanBP2 as the MITF-M
cargo is, and released in the cytosol, where UHRF1 stays and DPPA3
returns to the nucleus to take another. So DPPA3 is catalytic over
the pulse, which is what overexpression of a small maternal protein
depleting the whole nuclear UHRF1 pool requires.

What changes, and who sees it. Nuclear active UHRF1 falls, and with
it H3 K23 and K18 ubiquitination, the doubly marked tail, DNMT1
recruitment and therefore maintenance methylation; the H3 tail freed
from UHRF1 is available to the KAT6A and KAT6B acetylation routes
instead. Hemimethylated CpG reading in l04_uhrf1_hemi falls on the
same pool. The supply and loss in l09_uhrf1 are untouched, so the
nuclear amount settles wherever export balances them, and the
cytosolic pool is where the exported enzyme accumulates. The export
itself takes one XPO1 and one Ran-GTP per pair while in transit,
both returned to the existing hydrolysis route, so the PMEL, NMD3,
PHAX and HuR cargoes compete with this one for the same exportin.

Borrowed. The l07_esbaf45 1/(U T) capture and 2 T residence for the
DPPA3:UHRF1 pair; Du 2019 measured the interaction by ITC but the
abstract gives no constant. The l05_mitf_exit export machine
unchanged, including its 1.5/T pore passage, 0.5/T abort and the
l08_cby1 transit and stripping rates. The 10 T free-factor lifetime
for DPPA3 and for the exported enzyme in the cytosol.

Assumed. One DPPA3 per UHRF1. Cytosolic release and the return of
DPPA3 to the nucleus are one step at 1/T, so re-import is lumped
into the release and no separate importin is charged. The paired
UHRF1 is treated as fully excluded from chromatin, an upper bound on
the competition Du 2019 measured as a shift in dynamics. The
exported UHRF1 is not re-imported within this pulse, which is the
other upper bound; a reimport route is the first thing to add. DPPA3
has no promoter, message or translation here, only an optional
effective supply, because nothing in this cell expresses it. Its
reported effects on DNMT1 itself and on TET activity are not
represented and are unknown, not zero.

Conditional on an oocyte-like or eight-cell-like cohort: DPPA3
starts at zero, so a somatic nucleus keeps its UHRF1 and its
maintenance methylation unchanged, which is also the comparison Du
2019 ran, somatic cells with and without overexpressed Stella.
Supply DPPA3 and compare nuclear and cytosolic UHRF1, the free H3
tail, the doubly ubiquitinated tail, DNMT1 recruitment, the
KAT6A route and the hemimethylated CpG reading, at matched UHRF1
supply. Count one DPPA3 and one UHRF1 in each paired, transiting and
delivered state, and one XPO1 and one Ran while in transit.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_cby1 as pore, l09_uhrf1 as reader
from runs.contributions.l05_mitf_exit import MitfExit
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class StellaCapture(BAF45Binding):
    source = (
        "R-HSA-9818495, PMID 31018966: Stella binds the plant homeodomain of "
        "UHRF1 and competes with the UHRF1-histone H3 tail interaction, so a "
        "paired UHRF1 is off chromatin. One DPPA3 per UHRF1, reversible, both "
        "returned on dissociation. Borrow the l07_esbaf45 1/(U T) capture and "
        "2 T residence; the ITC constant is not in the abstract."
    )


class StellaExit(MitfExit):
    source = (
        "R-HSA-9818495, PMID 31018966: the complex moves to the cytoplasm. "
        "Borrow the l05_mitf_exit machine unchanged, one XPO1 and one Ran-GTP "
        "per pair, 1.5/T pore passage, 0.5/T abort and RanBP2 stripping, with "
        "both carriers passed to the existing hydrolysis route. The exportin "
        "is assumed, since the event names none."
    )


class CytosolicRelease(Component):
    source = (
        "PMID 31018966, direction only. Assume the delivered pair comes apart "
        "in 1 T, leaving UHRF1 in the cytosol and returning DPPA3 to the "
        "nucleus, with re-import lumped into the same step and no importin "
        "charged. This is what makes DPPA3 catalytic over the pulse."
    )
    delivered: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    dissociation = parameter(1 / T, nonnegative=True)
    separate = cycle(
        rate=dissociation * delivered,
        per_cycle=[spend(1, delivered), form(1, carrier), form(1, cargo)],
        publish_extent=True,
    )


dppa3, pair, transiting = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "nuclear_dppa3", "dppa3_uhrf1", "xpo1_ran_dppa3_uhrf1",
))
arrived, delivered, exported = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "xpo1_ran_dppa3_uhrf1", "cytosolic_dppa3_uhrf1", "cytosolic_uhrf1",
))
# Active nuclear UHRF1 keeps its one policy in l09_uhrf1, XPO1 its one in
# l04_phax, nuclear Ran-GTP its one in l05_xpot. RanBP2 is read and retained
# at stripping, not spent, and the stripped carrier pool is only formed. Of
# the stocks declared here DPPA3, the pair and the transiting complex each
# have two spenders and take a policy; the rest have one.
parts: tuple[Component, ...] = (
    *(RemodelerAccess(pool=s).named(f"l07b_dppa3_access_{name}")
      for s, name in ((dppa3, "free"), (pair, "pair"), (transiting, "transit"))),
    StellaCapture(scaffold=dppa3, partner=reader.enzyme, assembled=pair).named("l07b_dppa3_uhrf1_capture"),
    StellaExit(cargo=pair, receptor=pore.xpo1, ran=pore.ran_gtp, bound=transiting,
               arrived=arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
               outside=delivered).named("l07b_dppa3_uhrf1_exit"),
    CytosolicRelease(delivered=delivered, carrier=dppa3, cargo=exported).named("l07b_dppa3_uhrf1_release"),
    synthesis(dppa3, 0 * U / T, source="Optional oocyte-like nuclear DPPA3 cohort."),
    degradation(dppa3, 0.1 / T, source="Borrow the 10 T free-factor lifetime; DPPA3's own is unknown."),
    degradation(exported, 0.1 / T, source="Borrow the l09_uhrf1 10 T nuclear ligase lifetime for the cytosolic pool."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cytosolic)}

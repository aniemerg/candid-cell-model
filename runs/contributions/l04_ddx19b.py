"""Release polyadenylated cap reporters at the cytoplasmic pore face.

Q9UMR2 GO:0016973 and GO:0016887. Human export machinery structures
and biochemical experiments (PMID 29899397) support DDX19 activation
at the cytoplasmic pore for export-factor removal. Count competent
DDX19B with NUP42 and NUP214 permissive. Assume each cap reporter
arrives polyadenylated and carrier-bound. One ATP to ADP per successful
release is an effective minimum. Repeated cycles and turnover
of the untracked carrier are implicit. Use the same ATP-dependent delay
for both cap states, before ATXN2L retention and ribosome loading.

Q53GS7 GO:0016973. Human reconstitution (PMID 29899397) supports
GLE1 activation without obligatory IP6. Assume rapid noncooperative
exchange with a buffered pool of folded pore GLE1. Normalize the
response at its assumed 1 U half-saturation to preserve the reference
delay. Apply the dependence only to productive release. Intrinsic
ATPase activity without export is outside this balance. Compare 0.1
vs 1 U GLE1 at equal cap input. Follow pore RNA, cumulative releases
and ATXN2L-accessible templates for shared translation starts. Each
release still moves one RNA and converts one ATP into one ADP and phosphate.

Q9NUU7 RHEA:13065. Human cell-line export results in
doi:10.1038/s41375-024-02343-2 support overlapping DDX19A and B
activity for a specific cargo. Test optional A availability for the
cap reporters, borrowing B kinetics and GLE1 dependence. No claim
of general equivalence or constitutive A recruitment.

Shared saturable enzyme access with 1 U half-saturation for combined RNA.
At unit ATP and enzyme and low cargo, assume 1 T mean residence like the
preceding transport step. No conversion to physical time or concentration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_pcif1 as caps, l10_exchange as energy
from runs.contributions import l04_nxf1 as tap, l09_srrt as cbc
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalExport(Component):
    source = "Q9UMR2. Both pore cohorts draw on the same active DDX19 pools."
    enzyme: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    gle1: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    receptor_cargo: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    backup = parameter(1 / (U * T), nonnegative=True)
    remodel = cycle(
        rate=(activity * enzyme + backup * alternative) * atp * cargo / (cargo + other + receptor_cargo + 1 * U) * (2 * gle1 / (gle1 + 1 * U)),
        per_cycle=[spend(1, cargo), spend(1, atp), form(1, adp), form(1, phosphate), form(1, released)],
        publish_extent=True,
    )


alternative = cell.stock(cytosol, "active_pore_ddx19a", U)
gle1 = cell.stock(cytosol, "pore_gle1", U)
active = cell.stock(cytosol, "active_pore_ddx19b", U)
plain = TerminalExport(
    gle1=gle1, enzyme=active, cargo=caps.plain_pore, other=caps.marked_pore, released=caps.plain,
    receptor_cargo=tap.arrived,
    atp=energy.atp_c, adp=energy.adp_c, alternative=alternative, phosphate=phosphate_c,
).named("ddx19b_am")
marked = TerminalExport(
    gle1=gle1, enzyme=active, cargo=caps.marked_pore, other=caps.plain_pore, released=caps.marked,
    receptor_cargo=tap.arrived,
    atp=energy.atp_c, adp=energy.adp_c, alternative=alternative, phosphate=phosphate_c,
).named("ddx19b_m6am")
parts: tuple[Component, ...] = (
    plain, marked,
    synthesis(alternative, 0 * U / T, source="Optional DDX19A pulse only."),
    degradation(alternative, 0.1 / T, source="Assume same lifetime as DDX19B."),
    synthesis(active, 0.1 * U / T, source="Effective DDX19B production and pore recruitment."),
    degradation(active, 0.1 / T, source="Assume a mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {alternative: 0 * U, active: 1 * U, gle1: 1 * U}


class TapRelease(Component):
    source = (
        "R-HSA-75098 and PMID 29899397. Retain one TAP:p15 and CBC "
        "per delivered Am RNA through the same ATP-dependent release as "
        "the two other cohorts. Lump reimport of released factors and "
        "later CBC exchange. ALY and SRm160 availability implicit. "
        "At matched cargo vary GLE1, following TAP available for H1.0 "
        "and CBC available to SRRT. Include cargo in both totals."
    )
    cargo: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    backup: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    _capacity = (plain.activity * enzyme + plain.backup * backup) * atp
    _accessible = cargo / (1 * U + cargo + unmarked + marked)
    release = cycle(
        rate=_capacity * _accessible * (2 * cofactor / (cofactor + 1 * U)),
        per_cycle=[spend(1, cargo), spend(1, atp), form(1, adp), form(1, pi),
                   form(1, pair), form(1, cbc), form(1, released)],
        publish_extent=True,
    )


handoff = TapRelease(cargo=tap.arrived, unmarked=caps.plain_pore, marked=caps.marked_pore,
                     enzyme=active, backup=alternative, cofactor=gle1, atp=energy.atp_c,
                     adp=energy.adp_c, pi=phosphate_c, pair=tap.pair, cbc=cbc.free,
                     released=caps.plain)
parts += (handoff,)

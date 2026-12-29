"""ATP-dependent lysosomal B12 export and finite cytosolic capture.

O14678, RHEA:17873, PMID 33845046 human ABCD4 liposomes support
outward transport and apparent Km 426 µM cobalamin. Count lysosomal
homodimers (PMID 31467407), including LMBD1 in each delivered
unit. Its 11.8 nmol/min/mg ATPase measurement does not
specify cargo flux. No conversion of assay specific activity to U/T.

Use the lysosomal lumen handle in l10_tcn2 despite its cytosol label
convention. Endosomal Cubam IF-B12 remains distinct until IF removal.
Include lumenal, exported and MMACHC-bound B12 in the CD320 balance.
This is unprocessed cargo, without assignment to matrix MMUT.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_tcn2 import vitamin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CobalaminExport(Component):
    source = (
        "Borrow saturable lumenal dependence only. Assume half occupancy "
        "at 0.25 U B12 (CD320 pulse scale), because lumen volume and U "
        "conversion are unresolved. At unit ATP and 0.25 U dimers match "
        "CD320 1/T entry at this load. One ATP per net RHEA transfer, "
        "buffer water and protons. PMID 25535791 motivates MMACHC capture. "
        "Assume unit binding and two-T residence, with processing omitted."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    half = parameter(0.25 * U)
    activity = parameter(2 / (U * T), nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    export = cycle(rate=activity * carrier * atp * lumen / (half + lumen),
                   per_cycle=[move(1, lumen, exported), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    bind = cycle(rate=encounter * acceptor * exported,
                 per_cycle=[move(1, acceptor, complexed), spend(1, exported)])
    detach = cycle(rate=release * complexed,
                   per_cycle=[move(1, complexed, acceptor), form(1, exported)])


class EscortDelivery(Component):
    source = (
        "R-HSA-9759206, PMID 27456980 mammalian ER-to-lysosome targeting. "
        "Assume one LMBD1 escort equivalent per preformed ABCD4 dimer, "
        "retained until joint retirement. Borrow 1 T unit encounter, "
        "2 T escape and 1 T transit from the receptor sorting model. "
        "Transport itself remains ABCD4 catalysis (PMID 33845046)."
    )
    precursor: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * precursor * escort,
                 per_cycle=[move(1, precursor, paired), spend(1, escort)])
    escape = cycle(rate=release * paired, per_cycle=[move(1, paired, precursor), form(1, escort)])
    deliver = flow(source=paired, target=carrier, rate=transit * paired, publish_total=True)


precursor = cell.stock(cytosol, "er_abcd4_dimers", U)
escort = cell.stock(cytosol, "er_lmbrd1", U)
paired = cell.stock(cytosol, "er_lmbrd1_abcd4", U)
active = cell.stock(lysosome, "abcd4_dimers", U)
exported = cell.stock(cytosol, "free_cobalamin", U)
acceptor = cell.stock(cytosol, "free_mmachc", U)
bound = cell.stock(cytosol, "mmachc_cobalamin", U)
route = CobalaminExport(carrier=active, lumen=vitamin, exported=exported, atp=atp_c,
                        adp=adp_c, pi=phosphate_c, acceptor=acceptor, complexed=bound)
parts: tuple[Component, ...] = (
    route, Access(pool=acceptor).named("mmachc_access"),
    # MMACHC capture here and ABCC1 export in l08_tcn2_binding both draw cytosolic cobalamin.
    Access(pool=exported).named("cytosolic_free_cobalamin_access"),
    EscortDelivery(precursor=precursor, escort=escort, paired=paired, carrier=active).named("abcd4_escortdelivery"),
    Access(pool=paired).named("lmbrd1_abcd4_access"),
    degradation(active, 0.1 / T, source="Retain previous 10 T lysosomal lifetime."),
    *(Access(pool=s).named(key) for s, key in (
        (precursor, "er_abcd4_access"), (escort, "er_lmbrd1_access"))),
    *(rule for protein in (precursor, escort, acceptor) for rule in (
        synthesis(protein, 0.025 * U / T, source="Assume 0.25 U free scale before pairing."),
        degradation(protein, 0.1 / T, source="Borrow ZnT lifetime. Protect occupied MMACHC."),
    )),
)
# Matched synthetic entry, transport and acceptor capacities.
start: dict[Stock, Quantity] = {precursor: 0.25 * U, escort: 0.25 * U, paired: 0 * U, active: 0.25 * U, acceptor: 0.25 * U, exported: 0 * U, bound: 0 * U}

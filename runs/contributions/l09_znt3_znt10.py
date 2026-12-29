"""A ZnT3:ZnT10 heterodimer moves cytosolic zinc into the lysosome for protons.

Complex Portal CPX-8464 (ECO:0000353, GO:0005765 lysosomal
membrane): SLC30A3 Q99726(1) and SLC30A10 Q6XR72(1), a
proton-coupled zinc antiporter that moves Zn2+ into endosomes and
lysosomes. PMID 26728129 (cultured cells): ZnT10 forms heterodimers
that are sorted to endolysosomal compartments, and their presence
changes EGF-induced MEK and ERK1/2 activity. PMID 33485965 reviews
ZnT dimers as Zn2+/H+ exchangers. Zinc flux by this particular
heterodimer was not measured and is a hypothesis, as l08_zinc states
for ZnT4:ZnT10.

The cell had ZnT3 only on synaptic vesicles (l11_znt3) and ZnT10
only inside the ZnT4:ZnT10 carrier of l08_zinc. Add optional
endolysosomal protomer pools of each, an assumed irreversible
pairing, and the antiport of l08_zinc on the paired carrier. Which
endolysosomal compartment holds the pair is not resolved. It is
placed on the lysosome, following the Complex Portal term.

What redistributes: one Zn2+ from the exchangeable cytosolic pool to
lysosomal stored zinc, for two lumenal protons released to the
cytosol side, across the lysosomal membrane. Other routes see three
things. Cytosolic zinc falls, which ZnT4:ZnT10, the ZnT4 homodimer,
vesicular ZnT3, ZnT2 and the ZNF658 sensor of l05_znf658 all read.
Lysosomal acid falls, which those lysosomal carriers need. The
displaced protons raise the reserve V-ATPase demand for ATP in
l08_zinc. The EGF and ERK effect of the paper is not built. Silent
without both protomer pulses.

Compare stored zinc, ZnT4:ZnT10 exchange and reserve ATP use at
equal zinc across protomer pulses. Count one ZnT3 and one ZnT10 per
carrier. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_zinc as z
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProtomerPairing(Component):
    source = (
        "CPX-8464, PMID 26728129. Assumed irreversible pairing at "
        "0.5/(U T), the initial protomer depletion l11_znt4 uses for "
        "its homodimer at equal protomers. Only the pair transports."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * first * second,
                     per_cycle=[spend(1, first), spend(1, second), form(1, paired)],
                     publish_extent=True)


class HeterodimerAntiport(z.ZincAntiport):
    source = (
        "CPX-8464. Borrow the l08_zinc law and value: low-load flux "
        "linear in carrier, zinc and lumenal acid at 0.5/(U U T), "
        "and 2 H+ per Zn2+ from the ZnT2 vesicle model "
        "(doi:10.1371/journal.pcbi.1006882). Forward net flux only."
    )


znt3, znt10, carrier = states = tuple(cell.stock(z.lysosome, name, U) for name in (
    "unpaired_znt3", "unpaired_znt10", "active_znt3_znt10",
))
parts: tuple[Component, ...] = (
    *(part for stock, label in ((znt3, "znt3"), (znt10, "znt10")) for part in (
        synthesis(stock, 0 * U / T, source="Optional endolysosomal protomer input. No Translation yet."),
        degradation(stock, 0.1 / T, source="Borrow the 10 T unpaired ZnT4 lifetime of l11_znt4."),
        Access(pool=stock).named("l09_unpaired_" + label + "_access"),
    )),
    ProtomerPairing(first=znt3, second=znt10, paired=carrier).named("l09_znt3_znt10_pairing"),
    HeterodimerAntiport(carrier=carrier, mobile=z.mobile, stored=z.stored, acid=z.acid,
                        displaced=z.displaced).named("l09_znt3_znt10_exchange"),
    degradation(carrier, 0.1 / T, source="Borrow the 10 T carrier lifetime of l08_zinc."),
)
# Cytosolic zinc and lysosomal acid keep the policies published in l11_znt4.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

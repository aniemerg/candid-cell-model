"""Ciliary residence of INPP5E couples ARL13B to TULP3 availability.

Compare PI4P and retained TULP3 with and without an ARL13B cohort in
a cilium supplied with PIP2. Free plus tethered ARL13B is conserved.
Free plus tethered INPP5E changes only by existing delivery and loss.
Count both hydrolysis extents toward released phosphate.

R-HSA-5624953 and PMID 34447983 distinguish direct ciliary retention
from initial entry. Interpret the free enzyme's existing 20 T retirement
as departure from this compartment. Assume tethering prevents departure
but preserves catalytic access. Do not add delivery, ARL3 exchange or a
second INPP5E supply. Hold nucleotide state fixed for this binding pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l01_inpp5e as phosphatase
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell


class CiliaryAnchor(Component):
    source = (
        "R-HSA-5624953. Assume 1:1 binding, 1 T capture at unit partners "
        "and 2 T residence as for ciliary TULP3. Allocate free INPP5E "
        "between binding and departure up to 2/T. Borrow unbound activity."
    )
    enzyme: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * anchor,
                 per_cycle=[spend(1, enzyme), spend(1, anchor), form(1, retained)])
    release = cycle(rate=off * retained,
                    per_cycle=[spend(1, retained), form(1, anchor), form(1, enzyme)])
    remove = cycle(
        rate=phosphatase.retention.activity * retained * substrate,
        per_cycle=[spend(1, substrate), form(1, product), form(1, phosphate)], publish_extent=True,
    )


anchor = cell.stock(cilium, "membrane_arl13b", U)
complexed = cell.stock(cilium, "arl13b_inpp5e", U)
route = CiliaryAnchor(
    enzyme=phosphatase.active, anchor=anchor, retained=complexed,
    substrate=phosphatase.pip2, product=phosphatase.pi4p, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {anchor: 0 * U, complexed: 0 * U}

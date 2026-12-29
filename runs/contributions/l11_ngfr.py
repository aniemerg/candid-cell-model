"""Optional neuronal p75NTR competes for the BDNF dimer pulse.

Compare full-length TrkB occupancy and AP2 departures at fixed BDNF
with varying p75 sites. Bound, captured and internal each hold one
dimer and one effective p75 unit. Captured also holds one intact neck.
Stop at internalization before long-range retrograde transport.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_kiaa0319 as pit
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_bdnf_s6 import ligand
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurotrophinBinding(SkaPairing):
    source = (
        "P08138 PMID 16843677 sympathetic neuron p75NTR binding and "
        "internalization of BDNF. Assume coexpression with TrkB in "
        "the neuronal pulse. Match 1/(U T) encounters and 0.5/T "
        "escape to TrkB.T1 without inferring equal affinity in vivo."
    )


class NeurotrophinEntry(pit.DirectSelection):
    source = (
        "PMID 16843677 partial clathrin dependence. Select the clathrin "
        "cohort only. Assume permissive adaptor contacts, no direct mu2 "
        "binding requirement. Borrow KIAA0319 encounter, abort and "
        "one GTP scission scales with stable ligand during uptake."
    )


free, bound, captured, internal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_p75ntr_sites", "p75ntr_bdnf", "p75ntr_bdnf_ap2_neck", "internal_p75ntr_bdnf"))
parts: tuple[Component, ...] = (
    NeurotrophinBinding(first=free, second=ligand, pair=bound),
    Access(pool=bound).named("p75ntr_release_or_entry"),
    NeurotrophinEntry(surface=bound, pit=pit.neck, captured=captured, internal=internal, membrane=pit.bud,
                      patch=pit.coated, epsin=pit.membrane, coat=pit.lattice, adaptor=pit.amph, team=pit.dynamin,
                      donor=pit.gtp, released=pit.gdp, pi=pit.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

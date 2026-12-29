"""https://www.nature.com/articles/nn1299_1063
Microtubule binding by CRIPT and its potential
role in the synaptic clustering of PSD-95 (Nature Neuroscience 1999).
Hippocampal neuron data support CRIPT-dependent PSD-95 and GKAP
clustering without requiring a change in NMDA receptor abundance.

Test an additional reversible tether on existing trapped assemblies.
Count one receptor, PSD-95, GKAP and SHANK1 per tether. Both new
complexes hold one lattice unit and a locally supplied CRIPT. Nuclear
spliceosome CRIPT remains a separate cohort. Follow DYNLL2 pairing
and accessible polymer at fixed total scaffold.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_mark1_dlg4 import trapped
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CriptContact(SkaPairing):
    source = (
        "Assume lattice capture before PDZ3 engagement and release before "
        "lateral pairing. Borrow SHANK1 1/(U T) encounter and 2 T dwell "
        "for both contacts. One dimer footprint as for MAP6D1."
    )


mobile = cell.stock(cytosol, "postsynaptic_cript", U)
attached = cell.stock(cytosol, "lattice_cript", U)
held = cell.stock(cytosol, "lattice_cript_nr2b_dlg4_gkap_shank1", U)
parts: tuple[Component, ...] = (
    CriptContact(first=mobile, second=polymer, pair=attached).named("cript_lattice"),
    CriptContact(first=attached, second=trapped, pair=held).named("cript_pdz3"),
    Access(pool=attached).named("lattice_cript_access"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, attached: 0 * U, held: 0 * U}

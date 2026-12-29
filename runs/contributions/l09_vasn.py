"""Q6EMK4. PMID 15247411 vascular smooth muscle vasorin binding
to TGF-beta and PMID 21170088 ADAM17-dependent release support a
soluble inhibitory form. Use a conditional vascular cohort with
pericellular access to mature TGF-beta1. Compare decorin recapture
and competing ADAM17 substrate processing. Count free plus occupied
ectodomains against stubs and one ligand dimer per occupied site.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_cilp import DiscRetention, ligand
from runs.contributions.l07_nrg1 import NrgCapture, NrgShedding, enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleTrap(DiscRetention):
    source = (
        "Assume a single exposed ligand contact after cleavage. "
        "Borrow decorin capture 1/(U T) and 1 T residence. Bound "
        "dimers are unavailable to other surface or matrix partners."
    )


surface, held, stub, soluble, trapped = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_vasn", "adam17_vasn", "vasn_stub", "soluble_vasn", "vasn_tgfb1",
    )
)
# Match NRG1 effective ADAM17 binding 1/(U T), 2 T escape and
# 1 T catalytic delay. Only the cleaved ectodomain can trap ligand.
parts: tuple[Component, ...] = (
    NrgCapture(scaffold=enzyme, partner=surface, assembled=held).named("adam17_vasn_capture"),
    Access(pool=held).named("adam17_vasn_access"),
    NrgShedding(held=held, enzyme=enzyme, stub=stub, released=soluble).named("shed_vasn"),
    SolubleTrap(core=soluble, partner=ligand, bound=trapped, off=1 / T).named("vasn_trap"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

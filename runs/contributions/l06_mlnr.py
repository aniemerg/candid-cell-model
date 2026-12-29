"""O43193. Use the l11_mln extracellular stock as a finite
hormone pulse for an MLNR-positive responder, leaving M-cell
production off. Do not assume autocrine signaling. Compare PLC
access to active Gq with a matched input to a competing receptor.
Include bound and ternary in motilin and MLNR totals, and count
one resting Gq in ternary until GDP release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l09_mrgprx4 import resting, active
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_mln import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotilinCapture(NeurokininBCapture):
    source = (
        "PDB 8IBV motilin-bound MLNR-Gq complex. Transfer the "
        "one-receptor topology to a closed human surface pulse. "
        "Assume sequential ligand then Gq capture 1/(U T), escape "
        "1/T, exchange 1/T at unit GTP as for TACR3. The structure "
        "does not determine encounter order or GDP residence."
    )


surface, bound, coupled = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_mlnr", "motilin_mlnr", "motilin_mlnr_gnaq_gdp",
))
parts: tuple[Component, ...] = (
    MotilinCapture(ligand=released, receptor=surface, bound=bound, ternary=coupled,
                   inactive=resting, engaged=active, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

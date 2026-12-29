"""PMIDs 12963728, 14966270 and 15647280, human NuA4 PDB
8XVG. Assign VPS72 to remodeling machinery and MEAF6 to the
acetyltransferase module. No direct contact inferred. Resolve
one of each per selected assembly, with all other partners in
two complementary sets. Nuclear pulse only. Substitute for part
of preassembled KAT5. Leave its basal supply and loss in l07_h4.

Compare independent H2A.Z deposition and H4K16 acetylation at
fixed localization signal while varying VPS72. Count one VPS72
in each remodeling module and new assembled unit through retirement,
similarly MEAF6 in each HAT module. The NuA4 reporter is unchanged.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_vps72 import free
from runs.contributions.l03_timm23_import import PamCompletion
from runs.contributions.l07_h4 import kat5
from runs.nuclear_inventory import cell, nucleus


class TipAssembly(PamCompletion):
    source = (
        "Assume stable nuclear modules within pulse. Match unit "
        "1/(U T) encounter for subunit capture and module joining. "
        "Assembled enzyme inherits existing H4 and H2A activity."
    )


meaf6, hat_set, remodel_set, hat, remodel = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_meaf6", "tip60_hat_without_meaf6", "ep400_set_without_vps72",
        "tip60_hat_with_meaf6", "ep400_set_with_vps72",
    )
)
parts: tuple[Component, ...] = (
    TipAssembly(subunit=meaf6, partners=hat_set, channel=hat).named("meaf6_hat"),
    TipAssembly(subunit=free, partners=remodel_set, channel=remodel).named("vps72_ep400"),
    TipAssembly(subunit=hat, partners=remodel, channel=kat5).named("tip60_module_join"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""doi:10.1074/jbc.M206140200. SREC-I and SREC-II extracellular
domains mediate heterophilic adhesion suppressed by oxidized LDL.
Represent the facing membrane as a finite SCARF2 contact pulse.
Assume adhesion and particle capture exclude each other on SCARF1.
No SCARF2 uptake assigned (PMID 34328698).

At fixed oxidized LDL vary facing sites and compare MSR1 capture
and lysosomal ester input. Add contact to each receptor total.
SCARF1 additionally counts particle-bound receptor. Only the latter
state contributes to tracer balance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_scarf1 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SrecContact(BAF45Binding):
    source = (
        "Assume one site per receptor and rapid separation on release. "
        "Match SCARF1 particle capture 1/(U T) and dissociation 0.5/T "
        "to isolate competition without measuring adhesion strength."
    )


opposing = cell.stock(cytosol, "opposing_scarf2", U)
contact = cell.stock(cytosol, "scarf1_trans_scarf2", U)
parts: tuple[Component, ...] = (
    Access(pool=receptor).named("scarf1_surface_access"),
    SrecContact(scaffold=receptor, partner=opposing, assembled=contact),
)
start: dict[Stock, Quantity] = {opposing: 0 * U, contact: 0 * U}

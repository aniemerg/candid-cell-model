"""CPX-101, PMID 16407954. Two antiparallel titin Z1-Z2 termini
assemble with one telethonin. Count one TCAP docking opportunity
in a mature bridge, allowing the shared MYOZ and CSRP3 recruitment
routes. These termini are distinct from ACTN2 Zr7 contacts and
calpain binding regions. No additional whole titin molecules implied.

For a resolved pulse replace 1 U preassembled l02_myoz3.sites
with 2 U termini and 1 U free TCAP. Compare calcineurin recruitment
between MYOZ3 and CSRP3 as termini vary. Free sites and every
downstream occupied site each hold one TCAP and two titin termini.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_myoz3 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TitinCrosslink(Component):
    source = (
        "Assume stable Z-disc incorporation over this pulse. Lump "
        "capture of two preoriented termini with one TCAP at 1 T "
        "per TCAP for a matched 2 U terminus input. No force model."
    )
    termini: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * U * T), nonnegative=True)
    link = cycle(rate=pairing * termini * termini * linker,
                 per_cycle=[spend(2, termini), spend(1, linker), form(1, bridge)],
                 publish_extent=True)


termini = cell.stock(cytosol, "titin_z1_z2_termini", U)
linker = cell.stock(cytosol, "free_telethonin", U)
parts: tuple[Component, ...] = (TitinCrosslink(termini=termini, linker=linker, bridge=sites),)
start: dict[Stock, Quantity] = {termini: 0 * U, linker: 0 * U}

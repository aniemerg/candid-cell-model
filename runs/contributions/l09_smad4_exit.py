"""R-HSA-870477 (Reactome release 99, BlackBoxEvent). SMAD4 (Q13485)
monoubiquitinated by TRIM33 moves from nucleoplasm to cytosol.
PMID 15820681 and PMID 19135894 (cultured human cells and Xenopus
embryos) place the ligase in the nucleus and the deubiquitinase
USP9X in the cytoplasm. Neither names the carrier or gives a rate.

l09_trim33 used to form the modified SMAD4 directly in the cytosol.
It now forms nuclear_monoub_smad4, and this file carries it out.
Assume the route of unmodified SMAD4: a leucine-rich export signal
read by CRM1 (XPO1), leptomycin B sensitive, in PMID 11074002 and
PMID 11265759 (cultured cells). That the K519 mark leaves this
signal usable is an assumption. Reuse the shared XPO1, Ran-GTP and
RanBP2 stripping of l08_cby1 through the MITF exit class.

The mark blocks SMAD2 pairing, so nuclear modified SMAD4 has no
nuclear consumer. An aborted export returns it with XPO1 and
Ran-GTP. Reuse begins only in the cytosol, where USP9X in
l09_trim33 frees SMAD4 for SMAD1, SMAD2 and SMAD3. A scarce XPO1 or
Ran-GTP therefore delays that return and holds SMAD4 out of all
three pairings. Each exit hands one XPO1 with Ran-GTP to the pore
stocks for hydrolysis and return. Silent without a TGFBR1 pulse.

Compare SMAD4 return and reporter output with MITF, cyclin D1 and
pre-60S export at fixed TRIM33 and varied XPO1. Count SMAD4 and its
ubiquitin in nuclear, XPO1-bound (both sides), cytosolic and
USP9X-bound stocks. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_mitf_exit import MitfExit, pore
from runs.contributions.l09_trim33 import exiting, modified
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ModifiedSmadFourExit(MitfExit):
    source = (
        "Assumed. One XPO1 and one Ran-GTP per modified SMAD4. Borrow "
        "the MITF values: unit-input capture 1/(U U T), 1.5/T passage, "
        "0.5/T abort and RanBP2 stripping 1/(U T). The mark stays on "
        "after stripping. Reimport of modified SMAD4 is neglected."
    )


bound = cell.stock(nucleus, "xpo1_ran_monoub_smad4", U)
arrived = cell.stock(cytosol, "xpo1_ran_monoub_smad4", U)
parts: tuple[Component, ...] = (
    ModifiedSmadFourExit(
        cargo=exiting, receptor=pore.xpo1, ran=pore.ran_gtp, bound=bound, arrived=arrived,
        ranbp2=pore.ranbp2, stripped=pore.stripped, outside=modified,
    ).named("l09_export_monoub_smad4"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, arrived: 0 * U}

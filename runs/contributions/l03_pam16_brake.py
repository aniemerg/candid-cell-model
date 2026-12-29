"""UPF-Q9Y3D7-Q96DA6. PAM16 restrains DNAJC19 stimulation of HSPA9.

UniProt Q9Y3D7 Function, PMID 20053669 (human proteins): MAGMAS,
PAM16, forms a stable subcomplex with the J protein DNAJC19 and
inhibits its stimulation of the mtHsp70 ATPase. l02_timm44 already
pairs the two and passes the pair into the import motor. An
unpaired DNAJC19 had no activity of its own there.

Here unpaired inserted DNAJC19 stimulates free HSPA9 to hydrolyze
ATP with no precursor in the channel. The chaperone is left in a
client-free ADP state until nucleotide exchange, spontaneous or
through GRPEL1. Pairing with MAGMAS removes DNAJC19 from this
route, taken as full inhibition, a limiting case. Stimulation
inside the assembled motor stays coupled to a precursor in
l03_p5cs.

Direction. More MAGMAS, less uncoupled ATP use and more free HSPA9
for the import pull and its other matrix clients. More DNAJC19
than MAGMAS, the reverse: matrix ATP is spent and HSPA9 is held
idle, so import through TIMM23 slows. PHB sites in l02_dnajc19
also take unpaired DNAJC19 away from this route.

Inserted DNAJC19 starts empty and has no default supply, so the
default cell is unchanged. DNAJC19 is a catalyst here and is
retained. Niu PMID 35579278 EV2 Tab3 row 8037: 3.77e5 DNAJC19
copies per hepatocyte, not mapped to U. Mathieson PMID 29449567
Data 2 rows 3243 and 1279 are not applied to the idle chaperone.
HSPA9 is conserved across free and idle forms. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_timm44 import pam18
from runs.contributions.l03_grpel1 import factor
from runs.contributions.l03_p5cs import motor
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class UncoupledStimulation(Component):
    source = (
        "Assumed. Unpaired DNAJC19 meets free HSPA9 at 0.3/(U T) at "
        "saturating ATP, with a 3 U ATP midpoint. At 3 U ATP this is "
        "0.15/(U T) against 1/(U T) for the coupled pull of l03_p5cs, "
        "since no precursor holds the chaperone at the channel. "
        "Exchange follows "
        "l03_grpel1: 10 T spontaneous, 1 T at unit free GRPEL1, "
        "which is read and not held. PMID 20053669 gives the "
        "direction of the MAGMAS effect and no rate."
    )
    j: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    exchanger: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    stimulation = parameter(0.3 / (U * T), nonnegative=True)
    half = parameter(3 * U, within=(0.001, 1000))
    spontaneous = parameter(0.1 / T, nonnegative=True)
    assisted = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=stimulation * j * chaperone * atp / (half + atp),
        per_cycle=[move(1, chaperone, idle), spend(1, atp), form(1, pi)],
        publish_extent=True,
    )
    exchange = cycle(
        rate=(spontaneous + assisted * exchanger) * idle,
        per_cycle=[move(1, idle, chaperone), form(1, adp)],
        publish_extent=True,
    )


idle = cell.stock(matrix, "hspa9_adp_without_client", U)
parts: tuple[Component, ...] = (
    UncoupledStimulation(j=pam18, chaperone=motor, idle=idle, exchanger=factor,
                         atp=atp_m, adp=adp_m, pi=phosphate).named("l03b_dnajc19_uncoupled_hspa9"),
)
# Free HSPA9 keeps its policy in l03_p5cs. Illustrative: deliver one U
# of inserted DNAJC19 and compare matrix ATP use and P5CS import at
# zero and one U of available MAGMAS.
start: dict[Stock, Quantity] = {idle: 0 * U}

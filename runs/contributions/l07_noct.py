"""Human CLOCK-dependent NOCT output feeds the existing matrix enzyme.

R-HSA-5663138 and PMID 18587630 support positive CLOCK:BMAL1 action
at the human NOCT E-box in Huh7 cells. Borrow this dependence only
for a responsive hepatic context. Select the same phosphorylated
dimer as BHLHE40. Choose matrix-targeted NOCT (Q9UK39, PMID 31147539).
Leave alternative cytosolic forms and RNA targets outside this pulse.

Reserve 0.001 U background promoter weight. Compare absent and 0.5 U
competent CLOCK pair with equal matrix NADP(H) and NADK2. Follow
induced message, matrix delivery, NAD+ recycling and phosphate.
Occupied holds one promoter and one dimer. The existing active supply
absorbs translation, import and processing. Only its rate changes.
No extra phosphate flux or new enzyme supply and loss owners.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l03_noct as matrix, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l07_sirt1_expression import SirtSupply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NoctSite(PromoterBinding):
    source = "PMID 18587630. Borrow BHLHE40 open fraction, 1/(U T) encounter and 2 T dwell."


class NoctOutput(MNTTemplate):
    source = "PMID 18587630. Assume one exported transcript per weighted Pol II completion."


class NoctSupply(SirtSupply):
    source = "Assume SIRT1-like induction ceiling of twofold and 0.001 U transcript midpoint."


vacant = cell.stock(nucleus, "noct_vacant", U)
bound = cell.stock(nucleus, "noct_clock_bmal1", U)
message = cell.stock(cytosol, "noct_induced_mrna", U)
inactive = cell.stock(cytosol, "noct_inactive_mrna", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, bound, message, inactive)}
supply, = (p for p in matrix.parts if isinstance(p, pt.Synthesis) and p.protein.key == matrix.enzyme.key)
parts: tuple[Component, ...] = (
    NoctSite(free=clock_bmal1, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    NoctOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("noct_decay"),
    NoctSupply(supply=supply.produce, message=message),
)

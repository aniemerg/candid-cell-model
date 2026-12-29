"""UPM-O95202 LETM1 Thr192 phosphorylation by PINK1.

UniProt O95202 PTM, PMID 29123128 (human cells, in vitro kinase
assay and neurons): PINK1 phosphorylates LETM1 at Thr192, and the
phosphorylated form transports calcium faster. Loss of PINK1 or a
T192A exchange lowered mitochondrial calcium release and uptake
through LETM1, and a phosphomimetic restored them.

l03_letm1 runs electroneutral Ca/2H exchange on one LETM1 pool.
Here PINK1 in transit across a polarized inner membrane, the
l03_pink1 form awaiting PARL, marks LETM1 with ATP from the
intermembrane side. The marked carrier stays in the inner membrane
and exchanges at twice the unmarked turnover, the same law in both
directions. A first-order removal returns it to the unmarked pool.

Connections. More PINK1 passing through the inner membrane speeds
matrix calcium release toward the IMS pool, against MCU loading,
and so lowers the matrix calcium that l10_dlst reads. PARL, which
clears this PINK1 form, and MPP, which holds it, now also set how
much LETM1 is marked. Depolarized mitochondria stop importing
PINK1, so the mark fades there.

Assumed and replaceable. The in-transit form is taken as an active
kinase, although full PINK1 activation is shown on the outer
membrane in l09_pink1_activation. PINK1 is read and retained. The
twofold gain is a magnitude choice. The source gives direction.
The phosphatase is unidentified, so removal is an effective rate
and its phosphate joins buffered phosphate. IMS ATP is taken as
cytosolic ATP through VDAC.

Inner membrane PINK1 starts empty, so the default cell is
unchanged. LETM1 is conserved across the two forms and both
retire at the l03_letm1 rate. Niu PMID 35579278 EV2 Tab3 row 2802:
4.83e5 copies per hepatocyte, not mapped to U. Mathieson PMID
29449567 Data 2 row 2405, 108.35 and 106.365 h, is not applied.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_letm1 import LetmExchange, active
from runs.contributions.l03_pink1 import incoming as pink1
from runs.contributions.l03_uniporter import calcium, matrix_calcium
from runs.contributions.l10_respiration import gradient
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Thr192Switch(Component):
    source = (
        "Assumed. Marking at 1/(U U T) in kinase, carrier and ATP, a "
        "unit encounter as for other kinase steps here. Removal with "
        "a mean 5 T by an unidentified phosphatase. PMID 29123128 "
        "gives the site, the kinase and the direction."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.2 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    unmark = cycle(rate=removal * marked,
                   per_cycle=[move(1, marked, plain)], publish_extent=True)


class MarkedExchange(LetmExchange):
    source = (
        "Same Ca/2H exchange law, midpoint and proton weighting as "
        "LetmExchange. Turnover 1/T per carrier, twice the unmarked "
        "0.5/T. The factor of two is assumed. The proton leg of that "
        "law now spends and forms shared drive equivalents, so the "
        "faster marked carrier also dissipates more of the gradient "
        "per unit time while exporting calcium."
    )


marked = cell.stock(matrix, "inner_membrane_letm1_pt192", U)
parts: tuple[Component, ...] = (
    Thr192Switch(kinase=pink1, plain=active, marked=marked,
                 atp=atp_c, adp=adp_c).named("l03b_letm1_thr192_switch"),
    MarkedExchange(carrier=marked, inside=matrix_calcium, outside=calcium, drive=gradient,
                   turnover=1 / T).named("l03b_letm1_pt192_exchange"),
    Access(pool=marked).named("l03b_letm1_pt192_access"),
    degradation(marked, 0.1 / T, source="Same borrowed 10 T residence as unmarked LETM1."),
)
# Unmarked LETM1 keeps its policy in l03_letm1. Illustrative: at fixed
# MCU loading supply PINK1 and compare matrix calcium and the two
# release totals at one and zero U of PARL.
start: dict[Stock, Quantity] = {marked: 0 * U}

"""Compare SERCA calcium uptake at fixed active cardiac CaMKII
with variable SPTBN4 docking. Only free kinase reaches the SR.
Count Thr17 and Ser16 marked monomers separately alongside unmarked
monomers and five chains per pentamer. Each new mark retains one Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_sptbn4 import free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_serca import monomer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CardiacPln(Component):
    source = (
        "OmniPath Q14012-P26678. PMID 3759968 canine heart "
        "calmodulin-dependent kinase evidence does not establish "
        "CAMK1. doi:10.1161/JAHA.113.000318 mouse cardiac CaMKII "
        "and PLN Thr17. Select existing active delta isoform in "
        "human cardiac scenario. Assume dilute single-mark branch "
        "only, no residual inhibition as for Ser16. Borrow PKA "
        "0.25/T at unit inputs and assume 2 T effective phosphate "
        "removal with buffered water. Existing PKA route shares PLN."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * enzyme * substrate * atp,
                 per_cycle=[move(1, substrate, modified), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=removal * modified, per_cycle=[move(1, modified, substrate), form(1, pi)])


marked = cell.stock(cytosol, "sr_pln_thr17_phosphate", U)
parts: tuple[Component, ...] = (
    CardiacPln(enzyme=free, substrate=monomer, modified=marked,
               atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}

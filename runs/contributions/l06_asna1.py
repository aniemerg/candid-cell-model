"""Compare VAMP2 targeting at equal free TRC40 supply with and without
basal hydrolysis. Count recovering dimers and their held ADP separately
from the client-bound cycle. Only free dimers pay the basal cost.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_bag6 import atpase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalGet3(Component):
    source = (
        "PMID 9712828 purified GST-human ASNA-I basal ATPase 18.5 +/- 8 "
        "nmol/min/mg. UniProt O43681 lists Vmax 16.6 nmol/min/mg and "
        "ATP Km 0.22 mM. For an assumed 66 kDa fusion, 1 mg contains "
        "15.15 nmol chains, suggesting 1.10/min per chain. Use one "
        "effective site per l11_bag6 dimer and illustrative 1 T = 1 min, "
        "1 U ATP = 1 mM locally. Assume ADP recovery in 0.5 T. The fusion "
        "assay does not calibrate client-driven insertion."
    )
    free: Stock = reads_amount(U)
    recovering: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1.1 / T, nonnegative=True)
    recovery = parameter(2 / T, nonnegative=True)
    basal = cycle(rate=turnover * free * atp / (0.22 * U + atp),
                  per_cycle=[move(1, free, recovering), spend(1, atp), form(1, phosphate)],
                  publish_extent=True)
    reset = cycle(rate=recovery * recovering, per_cycle=[move(1, recovering, free), form(1, adp)])


recovering = cell.stock(cytosol, "client_free_asna1_adp", U)
parts: tuple[Component, ...] = (
    BasalGet3(free=atpase, recovering=recovering, atp=atp_c, adp=adp_c, phosphate=phosphate_c),
)
start: dict[Stock, Quantity] = {recovering: 0 * U}

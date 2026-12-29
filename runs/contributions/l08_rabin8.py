"""Ciliated epithelial pulse with exchange-competent basal RAB3IP.

Reactome R-HSA-5617816 and PMID 17574030. Count RAB3IP localized
with the basal body, transition-zone partners and RAB11A-GTP-positive
vesicles as one active equivalent. Assume those partners permissive
during the pulse. Reuse l08_bloc3 exchange and pooled hydrolysis
kinetics for a conserved RAB8A cohort, with free and Rab-bound GTP
and GDP counted together and phosphate buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_pkd2 import chains
from runs.contributions.l08_bloc3 import BlocExchange
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CiliaryChannelDelivery(Component):
    source = (
        "PMID 21321097, epithelial cell trafficking of polycystin-2. "
        "Extrapolate Rab8a dependence to human PKD2 delivery, assuming "
        "1 T transit at unit active Rab and a finite preciliary cohort. "
        "No assumption of traversal of the entire Golgi stack."
    )
    rab: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    delivery = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=waiting, target=arrived, rate=delivery * rab * waiting,
                   publish_total=True)


gef = cell.stock(cytosol, "basal_body_active_rab3ip", U)
resting = cell.stock(cytosol, "rab8a_gdp", U)
active = cell.stock(cytosol, "rab8a_gtp", U)
waiting = cell.stock(cytosol, "preciliary_pkd2_chains", U)
exchange = BlocExchange(gef=gef, inactive=resting, active=active, donor=gtp,
                        displaced=gdp).named("rab3ip_rab8a")
delivery = CiliaryChannelDelivery(rab=active, waiting=waiting, arrived=chains)
supply = synthesis(gef, 0 * U / T, source="Localized pulse with no continuing recruitment.")
loss = degradation(gef, 0.1 / T, source="Borrow 10 T active residence from l08_bloc3.")
parts: tuple[Component, ...] = (exchange, delivery, supply, loss)
# Vary localized GEF at equal positive resting Rab, GTP and waiting chains.
# Follow PKD2 sodium influx. Count waiting + arrived + four per channel.
start: dict[Stock, Quantity] = {gef: 0 * U, resting: 0 * U, active: 0 * U, waiting: 0 * U}

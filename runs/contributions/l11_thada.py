"""In the beta-cell comparison set route.association to 1/(U T).
At equal SERCA2b vary FTSJ1 and compare tRNA C32 methylation and
ER calcium filling. Count held in both THADA and pump totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_ftsj1 import free_thada
from runs.contributions.l11_tunar import TunarPump
from runs.contributions.l11_tmem64 import pump, calcium, stored, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ThadaPump(TunarPump):
    source = (
        "Q6YHU6 doi:10.1038/s41467-023-36680-0 mouse beta cells, "
        "THADA association with SERCA2 and reduced ER filling. Assume "
        "a human SERCA2b cohort with one mutually exclusive THADA site "
        "fed from the FTSJ1-accessible pool. Borrow pTUNAR encounter "
        "and 1 T residence only when enabled. Test half pump turnover "
        "while bound with unchanged calcium midpoint and two calcium "
        "per ATP. This limits coupled cycles without assuming ATP "
        "slippage or RyR2 opening. Free protein renewal stays upstream."
    )


held = cell.stock(cytosol, "thada_serca2b", U)
route = ThadaPump(enzyme=pump, regulator=free_thada, complex=held, free=calcium,
                  lumen=stored, atp=atp_c, adp=adp_c, pi=phosphate_c,
                  association=0 / (U * T), gain=0.5)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {held: 0 * U}

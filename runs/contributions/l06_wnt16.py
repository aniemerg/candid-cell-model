"""Q9UBV4. Test WNT16 alone and with WNT3A at fixed LRP6 in an
illustrative mesenchymal context. Follow WNT3A capture and Axin
recruitment separately. A positive WNT16 priming flux need not
increase total downstream signaling under competition. Count one
ligand per complex or priming extent, one ATP per committed receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_wnt1 import WntOnePriming, client, receptor, primed, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntSixteenPriming(WntOnePriming):
    source = (
        "PMC4392888 osteoblast canonical signaling and Ann Rheum Dis "
        "76:218 human articular chondrocyte weak AXIN2 response. "
        "Model receptor competition as a hypothesis. Assume compatible "
        "FZD, WNT1 binding and release, but one tenth the unit-input "
        "GSK3B priming rate. No affinity or transfer rate inferred "
        "from transcript fold changes."
    )


outside = cell.stock(cytosol, "external_wnt16", U)
bound = cell.stock(cytosol, "surface_wnt16_fzd_lrp6", U)
route = WntSixteenPriming(ligand=outside, receptor=receptor, engaged=bound, kinase=client,
                           product=primed, atp=atp_c, adp=adp_c, activity=0.1 / (U * U * T))
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {outside: 0 * U, bound: 0 * U}

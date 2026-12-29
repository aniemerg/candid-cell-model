"""Human-GEM 2.2.0 MAR20084 (CC BY 4.0), RHEA:41300.
At fixed CERS4 compare free oleate delivered to ACSL1 over
CERT availability. PMID 15596449 supports C18 transfer.
Apply C20:1 contact response to 9Z C18 as a dilute tracer.
Retain one oleoyl chain until ACER3 cleavage at either site.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_acer3_n9_golgi import transit
from runs.contributions import l06_acer3_oleate as er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


ceramide = cell.stock(cytosol, "golgi_ceramide_c18_1", U)
parts: tuple[Component, ...] = transit("cer_c18_1", er.ceramide, ceramide, er.n9.sphingosine, er.oleate)
start: dict[Stock, Quantity] = {ceramide: 0 * U}

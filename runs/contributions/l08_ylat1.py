"""Q9UM01 RHEA:70831. Basolateral 4F2hc:y+LAT1 heterodimers.
PMID 9878049 reports heterologous exchange. Use 31.7 µM apparent
leucine Km with 0.1 M NaCl as a proxy (0.317 U at 100 µM/U).
Exclude the LiCl measurement. The affinity proxy does not imply
the model sodium amount corresponds to the assay concentration.

At matched surface amount and dilute bath leucine compare y+LAT1
versus y+LAT2 alone for cytosolic arginine available to ARG1.
Each net outward arginine corresponds to one inward lysine or one neutral amino acid plus Na.
MAR07102 includes histidine competition as for y+LAT2.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_ylat2 import (
    exchange_type, alanine, outside_ala, ornithine, orn_outside, lys_c, lys_out, his, hist_out, arginine, bath, leucine, outside_leu, sodium_in, sodium_out,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


# Match the y+LAT2 arginine proxy, sodium scale and reversible turnover
# while varying only the leucine term. Count heavy chain once per
# preassembled carrier, with no exchange of subunits in this pulse.
carrier = cell.stock(cytosol, "basolateral_slc7a7_4f2hc", U)
Exchange = exchange_type(0.317 * U)
route = Exchange(carrier=carrier, ai=arginine, ao=bath, li=leucine,
                     lo=outside_leu, ni=sodium_in, no=sodium_out, hi=his, ho=hist_out,
                     ki=lys_c, ko=lys_out, oi=ornithine, oo=orn_outside,
                     ali=alanine, alo=outside_ala).named("ylat1")
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional assembled epithelial surface cohort."),
    degradation(carrier, 0.1 / T, source="Match y+LAT2 10 T mean residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}

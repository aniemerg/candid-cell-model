"""Compare YARS1 charging and MAOA available for serotonin at
equal PAH supply. C9 tyrosine releases one CO2 and yields a C8
amine, then a C8 aldehyde and ammonium. Only l10_maoa reoxidizes
the reduced flavin and releases peroxide.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l06_trace_amine import TraceAmineTurnover, active, gas, resting, reduced, ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TyramineTurnover(TraceAmineTurnover):
    source = (
        "MAR06787 P20711 RHEA:14346, UniProt P21397. Select MAOA "
        "from possible monoamine oxidases. Assume dilute accessible "
        "substrates and trace DDC activity as for tryptophan, "
        "0.01/(U T) versus 1/(U T) deamination. Buffer H+ and water."
    )


tyramine = cell.stock(cytosol, "tyramine", U)
aldehyde = cell.stock(cytosol, "4_hydroxyphenylacetaldehyde", U)
parts: tuple[Component, ...] = (
    TyramineTurnover(ddc=active, precursor=l_tyr, amine=tyramine, carbon=gas,
                     oxidase=resting, flavin_reduced=reduced, aldehyde=aldehyde, nitrogen=ammonium),
)
start: dict[Stock, Quantity] = {tyramine: 0 * U, aldehyde: 0 * U}

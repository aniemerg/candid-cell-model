"""Optional apical cystine exchange draws on LAT2's neutral substrate pool.

Count light and heavy chain equivalents separately. One of each enters
a transport unit. Follow intact cystine before reduction, and return the
counter-substrate to the same external pool available to LAT2 and LAT3.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l11_lat2 import leucine, outside_leu
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ApicalAssembly(Component):
    source = (
        "PMC7159911 human b0,+AT-rBAT cryo-EM. Count paired transporter "
        "units within the dimer of heterodimers, assuming independent "
        "light-chain sites. Pool maturation and targeting after association. "
        "No spontaneous dissociation of disulfide-linked pairs. Assume "
        "stable heavy and light chain pulse with 1 T assembly at unit supply."
    )
    light: Stock = reads_amount(U)
    heavy: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * light * heavy,
        per_cycle=[spend(1, light), spend(1, heavy), form(1, surface)],
    )


class CystineExchange(Component):
    source = (
        "P82251 rows 352908 and 352918 (IMP). Human SLC3A1 UniProt "
        "Function: extracellular cystine and intracellular neutral amino "
        "acids. Assume a short inward cystine drive with leucine as the "
        "counter-substrate and extend the cation/neutral 1:1 ratio to "
        "this pair. Borrow synthetic LAT2 exchange rate. No net sodium."
    )
    surface: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(0.5 / (U * U * T), nonnegative=True)
    import_cystine = cycle(
        rate=turnover * surface * outside * neutral,
        per_cycle=[move(1, outside, inside), move(1, neutral, returned)],
        publish_extent=True,
    )


light = cell.stock(cytosol, "unpaired_slc7a9", U)
heavy = cell.stock(cytosol, "unpaired_slc3a1", U)
surface = cell.stock(cytosol, "apical_slc7a9_rbat", U)
outside = cell.stock(cytosol, "cystine_outside", U)
inside = cell.stock(cytosol, "cystine", U)
assembly = ApicalAssembly(light=light, heavy=heavy, surface=surface)
exchange = CystineExchange(
    surface=surface, outside=outside, inside=inside, neutral=leucine, returned=outside_leu,
)
# Net assembly supplies the active pool. Retirement removes both chains.
loss = degradation(surface, 0.05 / T, source="Borrow PEPT1 surface lifetime of 20 T.")
parts: tuple[Component, ...] = (assembly, exchange, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (light, heavy, surface, outside, inside)}

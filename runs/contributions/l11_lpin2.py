"""Connect GPAT4 and GPAT3 production of dioleoyl PA to CEPT1.

Compare ER PC synthesis during an oleoyl-CoA pulse at equal Mg and
varying lipin 2. Track a glycerol backbone and one free phosphate per
DAG formed. ER DAG pools chain identities after transfer. Keep the
separate sn-2 palmitate Rab18 tracer scenario off for this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_gpat3 import pa
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_pigg import dag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LipinTwo(Component):
    source = (
        "Q92539 RHEA:27429 PMID 18694939, PMC4140300 purified lipin "
        "2 on lipid assemblies. Assume permissive membrane charge "
        "and an already associated cohort with access to dioleoyl PA. "
        "Borrow lipin 1 1/T dilute turnover at unit substrate and "
        "saturating Mg. Assume 1 U Mg half response. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    convert = cycle(rate=activity * enzyme * substrate * magnesium / (half + magnesium),
                    per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "er_associated_lpin2", U)
parts: tuple[Component, ...] = (
    LipinTwo(enzyme=active, magnesium=mg_in, substrate=pa, product=dag, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional ER-associated lipin 2 pulse."),
    degradation(active, 0.05 / T, source="Borrow GPAT3 20 T membrane lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

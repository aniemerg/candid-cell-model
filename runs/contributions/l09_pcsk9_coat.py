"""R-HSA-6784729, R-HSA-6784738 and PMID 22764087. Resolve an extra DAB2 pit
route alongside l08_ldlr background entry. One intact PCSK9-LDLR
pair occupies one AP2/clathrin site through endosomal arrival.
Use l11_ldl_clasp footprint including EPN3, lipid and DAB2. Compare
native LDL arrival at matched coat input. Count both intermediates
in receptor, ligand and coat totals. Commitment ends recycling.
Hepatocyte subunit abundance and lifetimes cannot identify ready
pit counts or transit time in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ldlr import ligand, surface, committed
from runs.contributions.l09_cdh1_lysosome import lysosome, protease, lumen
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ldl_clasp import ready, competent, pit
from runs.contributions.l12_trak1 import loaded, idle, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PcskTransit(Component):
    source = (
        "Assume cooperative capture and reversible occupancy on the "
        "LDL clasp scale of 1 T per unit inputs and 2 T residence. "
        "Borrow TRAK1 one dynamin GTP equivalent and scission rate. "
        "Pool uncoating and pit reuse at 1/T after arrival."
    )
    cargo: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    dynamin: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    select = cycle(rate=on * receptor * site * cargo,
                   per_cycle=[move(1, site, selected), spend(1, receptor), spend(1, cargo)])
    escape = cycle(rate=off * selected,
                   per_cycle=[move(1, selected, site), form(1, receptor), form(1, cargo)])
    enter = cycle(rate=transit * selected * dynamin,
                  per_cycle=[move(1, selected, internal), move(1, dynamin, released),
                             form(1, gdp), form(1, pi)], publish_extent=True)
    uncoat = cycle(rate=reset * internal,
                   per_cycle=[move(1, internal, terminal), form(1, coat), form(1, adaptor)])


class PcskDigestion(Component):
    source = (
        "PMID 22764087. Coat and DAB2 already released in uncoat. "
        "Include the background committed cohort, excluding PC5-cleaved "
        "PCSK9. Assume 2 T for arrival as for CDH1 but omit Hrs and "
        "ubiquitin. Borrow EGFR terminal cleavage 1/(U T) with water "
        "buffered and one tracer leucine per cargo protein. Retain all "
        "other residues in separate ledgers, including PCSK9 prosegment."
    )
    committed: Stock = reads_amount(U)
    lysosomal: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ligand_rest: Stock = reads_amount(U)
    receptor_rest: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=transit * committed, per_cycle=[move(1, committed, lysosomal)])
    digest = cycle(rate=activity * enzyme * lysosomal,
                   per_cycle=[move(1, lysosomal, receptor_rest), form(1, ligand_rest),
                              form(2, leucine)], publish_extent=True)


# Compare lumenal leucine supply at equal pit capture. Count arrived
# in both receptor and ligand totals, then their respective remnants.
arrived, pcsk_rest, ldlr_rest = tuple(cell.stock(lysosome, name, U) for name in (
    "luminal_pcsk9_ldlr", "pcsk9_residual_units", "ldlr_pcsk9_residual_ldlr",
))
selected = cell.stock(cytosol, "surface_coated_pcsk9_ldlr", U)
internal = cell.stock(cytosol, "endosomal_coated_pcsk9_ldlr", U)
parts: tuple[Component, ...] = (
    PcskDigestion(committed=committed, lysosomal=arrived, enzyme=protease,
                  ligand_rest=pcsk_rest, receptor_rest=ldlr_rest, leucine=lumen),
    PcskTransit(cargo=ligand, receptor=surface, site=ready, selected=selected, internal=internal,
                dynamin=loaded, released=idle, gdp=gdp, pi=phosphate_c, coat=competent,
                adaptor=pit, terminal=committed),
    Access(pool=selected).named("coated_pcsk9_ldlr_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (selected, internal, arrived, pcsk_rest, ldlr_rest)}

"""Compare AP1 access to exposed hydrolases at matched RIN3 and
variable Rab31-GDP. Count one hydrolase and one receptor site per
loaded unit. Sum free and bound GTP and GDP. One phosphate returns
per Rab reset. Keep CD-MPR distinct from the CI-MPR return route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l09_nagpa import exposed, monoester
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MprExport(Component):
    source = (
        "R-HSA-8877311 PMID 21586568 RIN3 exchange on Rab31, PMID "
        "19345684 CD-MPR transport to endosomes. Assume Rab31 can "
        "access the TGN after GDI release. Select one M6P-exposed "
        "cargo per effective CD-MPR site, permissive ions and rapid "
        "cargo release on arrival. Stop before receptor return. Match "
        "NAGPA unit sorting and BLOC3 unit exchange, free 0.25/T reset. "
        "Assume 2 T escape, two pools/T access and buffered water."
    )
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    sorted_client: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=limit * active, grant=proportional)
    exits = share(loaded, capacity=limit * loaded, grant=proportional)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    sorting = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=exchange * gef * inactive * donor,
                     per_cycle=[move(1, inactive, active), move(1, donor, displaced)], publish_extent=True)
    hydrolyze = cycle(rate=reset * active, per_cycle=[move(1, active, inactive), form(1, pi)])
    load = cycle(rate=binding * receptor * client,
                 per_cycle=[move(1, receptor, loaded), spend(1, client)])
    unload = cycle(rate=escape * loaded, per_cycle=[move(1, loaded, receptor), form(1, client)])
    export = cycle(rate=sorting * active * loaded,
                   per_cycle=[move(1, loaded, arrived), form(1, sorted_client),
                              move(1, active, inactive), form(1, pi)], publish_extent=True)


gef, inactive, active, receptor, loaded, arrived = (
    cell.stock(cytosol, name, U) for name in
    ("available_rin3", "rab31_gdp", "rab31_gtp", "tgn_cd_mpr", "tgn_cd_mpr_hydrolase", "endosome_cd_mpr")
)
parts: tuple[Component, ...] = (
    MprExport(gef=gef, inactive=inactive, active=active, donor=gtp, displaced=gdp, pi=phosphate_c,
              receptor=receptor, client=exposed, loaded=loaded, arrived=arrived, sorted_client=monoester),
    synthesis(gef, 0 * U / T, source="Optional membrane-accessible RIN3 pulse."),
    degradation(gef, 0.1 / T, source="Borrow RIC1 10 T GEF lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gef, inactive, active, receptor, loaded, arrived)}


# RIN3 (UniProt Q8TB24, GO:0031267) supplies the cytosol pool read by MprExport.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RIN3", gef, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

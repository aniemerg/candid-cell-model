"""Compare native LDL arrival with EGFR capture and AAK1 marking.

The final l02_galnt11 loop binding 'bound' is the sialylated LDLR
carrying one native LDL. Use only that first-pass cohort. Sum LDL and
receptor including selected and entered. All three states hold one AP2, EPN3,
PIP2, clathrin and DAB2 each. Count DAB2 in recruited and free pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_galnt11 import bound as capped_ldl, delivered
from runs.contributions.l08_ldlr import internal
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l11_dab2 import pit
from runs.contributions.l12_trak1 import loaded, idle, gdp, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LdlClasp(Component):
    source = (
        "Reactome R-HSA-8867756. PMID 16870701 supports common coated "
        "pits with DAB2 and LDLR. Select DAB2 from redundant adaptors "
        "and one APOB particle per receptor. Assume EPN3-compatible "
        "AP2 sites and one DAB2 each. Treat native LDL first-pass "
        "uptake as background and resolve additional capture here. "
        "R-HSA-171141 PMID 16984970 fibroblast DAB2 route without "
        "LDLRAP1. AP2 present but not the cargo selector. Match PCSK9 "
        "scission 1/(U T) with one loaded dynamin equivalent, then "
        "pool uncoating, acid release and coat reuse at 1/T. Borrow "
        "1 T association and 2 T residence from EGFR selection. "
        "Share available DAB2 and its complexes above two pools/T. "
        "Preserve existing coat and LDL counts. Hepatocyte totals "
        "(PMID 35579278) do not resolve surface complexes."
    )
    site: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(adaptor, capacity=limit * adaptor, grant=proportional)
    site_access = share(ready, capacity=limit * ready, grant=proportional)
    cargo_access = share(selected, capacity=limit * selected, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    entered: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    scission = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * adaptor * site,
                    per_cycle=[move(1, site, ready), spend(1, adaptor)])
    detach = cycle(rate=release * ready, per_cycle=[move(1, ready, site), form(1, adaptor)])
    capture = cycle(rate=binding * ready * cargo,
                    per_cycle=[move(1, ready, selected), spend(1, cargo)])
    escape = cycle(rate=release * selected, per_cycle=[move(1, selected, ready), form(1, cargo)])
    enter = cycle(rate=scission * selected * motor,
                  per_cycle=[move(1, selected, entered), move(1, motor, idle),
                             form(1, gdp), form(1, pi)], publish_extent=True)
    deliver = cycle(rate=transit * entered,
                    per_cycle=[move(1, entered, site), form(1, receptor), form(1, particle), form(1, adaptor)],
                    publish_extent=True)


ready = cell.stock(cytosol, "ap2_epn3_dab2_pit", U)
selected = cell.stock(cytosol, "ap2_epn3_dab2_ldlr_ldl", U)
entered = cell.stock(cytosol, "internal_coated_dab2_ldlr_ldl", U)
parts: tuple[Component, ...] = (
    LdlClasp(site=competent, adaptor=pit, ready=ready, cargo=capped_ldl,
             entered=entered, motor=loaded, idle=idle, gdp=gdp, pi=phosphate_c,
             selected=selected, receptor=internal, particle=delivered),
)
start: dict[Stock, Quantity] = {ready: 0 * U, selected: 0 * U, entered: 0 * U}


"""P49759, PMID 10480872. Represent CLK1 phosphorylation of
nuclear SRSF3 with one effective RS-domain phosphate. Assume it
moves free adaptor out of the low phosphorylation class that
supports YTHDC1 interaction (HeLa m6A export PMID 28984244,
review PMC10321290). Apply to an optional reader pulse on the
existing methylated minor RNA. Compete with TREX-2. Compare CLK1
at fixed reader and NXT1 for marked export and free adaptor.
Each held RNA contains one YTHDC1 and one SRSF3, each loaded
RNA also reserves one TAP pair. Count modified protein through
the short pulse until PPM1G removal in l04_ppm1g_srsf3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l04_clk1 as clk, l04_trex as cargo, l04_srsf3 as sr, l04_nxf1 as tap
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis
from runs.nuclear_inventory import cell, nucleus


class MethylatedExport(Component):
    source = (
        "Borrow CLK1 1 T unit-input transfer and TAP 1 T loading "
        "and passage. Assume rapid adaptor recycling after export "
        "and 2 T undocking time without TAP."
    )
    # P84103 annotates CLK3 phosphorylation, PMID 9637771 for
    # CLK3-dependent SR redistribution. Assume the same effective
    # class and per-unit transfer as CLK1 without site identity.
    # Compare CLK3 pulses at low CLK1 for YTHDC1 cargo capture
    # and unoccupied SRSF3 available to Microprocessor.
    clk3: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * factor * atp,
                 per_cycle=[move(1, factor, modified), move(1, atp, adp)])
    alternate = cycle(rate=transfer * clk3 * factor * atp,
                      per_cycle=[move(1, factor, modified), move(1, atp, adp)], publish_extent=True)
    recognize = cycle(rate=association * factor * reader * message,
                      per_cycle=[move(1, message, bound), spend(1, factor), spend(1, reader)])
    detach = cycle(rate=off * bound,
                   per_cycle=[move(1, bound, message), form(1, factor), form(1, reader)])
    load = cycle(rate=capture * bound * pair, per_cycle=[move(1, bound, loaded), spend(1, pair)])
    export = cycle(rate=transit * loaded,
                   per_cycle=[move(1, loaded, exported), form(1, pair), form(1, reader), form(1, factor)],
                   publish_extent=True)


modified, reader, bound, loaded = (
    cell.stock(nucleus, key, U) for key in
    ("clk1_phospho_srsf3", "available_ythdc1", "minor_ythdc1_srsf3", "tap_minor_ythdc1_srsf3")
)
clk3 = cell.stock(nucleus, "active_clk3", U)
parts: tuple[Component, ...] = (
    Access(pool=sr.srsf3).named("srsf3_access"),
    Access(pool=cargo.processing.marked_ready).named("minor_m6a_ready_access"),
    Access(pool=bound).named("ythdc1_srsf3_access"),
    synthesis(clk3, 0 * U / T, source="Optional active nuclear input as for CLK2."),
    degradation(clk3, 0.05 / T, source="Borrow 20 T CLK1 lifetime."),
    MethylatedExport(clk3=clk3, kinase=clk.active, factor=sr.srsf3, modified=modified,
                     atp=clk.atp_c, adp=clk.adp_c, reader=reader, message=cargo.processing.marked_ready,
                     bound=bound, pair=tap.pair, loaded=loaded, exported=cargo.wmm.marked),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (clk3, modified, reader, bound, loaded)}


# CLK3 (UniProt P49761, RHEA:17989) supplies the nucleus pool read by MethylatedExport.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "CLK3", clk3, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

"""Phosphocysteine occupancy links PRL2 catalysis to magnesium retention.

In a low external Mg pulse compare cytosolic Mg available to APC1 with
and without the phosphotyrosine tracer. Count PRL2 as free, modified
or bound to CNNM4. Include both PRL intermediates in tracer phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l07_slc41a1 import mg_in, mg_out
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ptp4a1 import PrlTurnover, substrate, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PrlTwo(PrlTurnover):
    source = (
        "Q12974 RHEA:10684 PMC5283600 PRL2 phosphocysteine blocks "
        "CNNM binding. Borrow PRL1 generic tracer 1/T unit transfer, "
        "20 T hydrolysis time and 2/T free enzyme access."
    )


class MagnesiumRetention(Component):
    source = (
        "PMC5283600 PRL2-CNNM3 interaction and HEK293 PRL3 inhibition "
        "of CNNM4-dependent efflux. Transfer inhibition to PRL2-CNNM4 "
        "as an isoform hypothesis. One PRL per accessible site. Assume "
        "unit capture and 2 T residence with fixed CNNM total. Model "
        "net Mg loss at SLC41A1 reference 0.05/T per unit site under "
        "outward drive. Counterions buffered, transport mechanism unresolved."
    )
    tracer: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transport = parameter(0.05 / (U * T), nonnegative=True)
    access = share(tracer, capacity=limit * tracer, grant=proportional)
    bind = cycle(rate=binding * enzyme * site, per_cycle=[move(1, site, held), spend(1, enzyme)])
    free = cycle(rate=release * held, per_cycle=[move(1, held, site), form(1, enzyme)])
    export = flow(source=inside, target=outside, rate=transport * site * inside, publish_total=True)


enzyme, modified, site, held = (
    cell.stock(cytosol, name, U) for name in
    ("active_ptp4a2", "ptp4a2_phosphocysteine", "available_cnnm4_sites", "cnnm4_prl2")
)
parts: tuple[Component, ...] = (
    PrlTwo(free=enzyme, intermediate=modified, substrate=substrate, product=product, phosphate=phosphate_c),
    MagnesiumRetention(tracer=substrate, enzyme=enzyme, site=site, held=held, inside=mg_in, outside=mg_out),
    synthesis(enzyme, 0 * U / T, source="Optional membrane PRL2 pulse."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T free lifetime, protected when occupied."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, modified, site, held)}


# PTP4A2 (UniProt Q12974, RHEA:10684) supplies the cytosol pool read by MagnesiumRetention.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PTP4A2", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

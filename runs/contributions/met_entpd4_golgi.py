"""Golgi ENTPD4 hydrolyzes three luminal nucleotide diphosphates.

Human Q9Y227, GO:0045134 and PMID 9556635 support UDP hydrolysis
and Golgi localization. GO:0004382, GO:0036384 and PMID 10858452
support GDP and CDP hydrolysis. Assume that the three activities
can coexist in one Golgi cohort with permissive divalent ions.
Buffer water. Exclude non-Golgi forms from the accessible fraction.

Each event transfers one intact nucleoside into a monophosphate and
releases one phosphate into the lumen. UMP can drive SLC35A2/A5
exchange. GMP can support GDP-fucose import via SLC35C1. CDP can
instead limit CDP-ribitol import when converted to CMP. Do not
consume activated sugars or CDP-ribitol itself. CANT1 and ENTPD6
already draw on the free nucleotide pools. No phosphate is delivered
directly to the cytosol.

Use the sum of the two mature outputs from bl_ost_entpd4.
Their existing client owns delivery through ER processing and loss
of both free forms. Assume rapid access to the Golgi lumen.
An illustrative fraction of 0.5 of either form is active there.
No catalytic or targeting advantage is assigned to the tracked
glycan. No additional protein is made, sequestered or degraded.

Approximate rapid competition with a single site per accessible
molecule. Substrate occupancy uses one common denominator. The sum
of the fluxes cannot exceed the largest turnover times accessible
enzyme. Midpoints in U and turnover coefficients in 1/T are
assumptions. They do not establish physiological selectivity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.bl_ost_entpd4 import client
from runs.contributions.l01_entpd6 import phosphate
from runs.contributions.l02_crppa import counter as cdp
from runs.contributions.l02_fut8 import counter as gmp, gdp
from runs.contributions.l03_dystroglycan import cmp, udp
from runs.contributions.l03_gale import counter as ump


class LuminalNucleotideHydrolysis(Component):
    source = (
        "Q9Y227 RHEA:64876, RHEA:22156, RHEA:64880. "
        "Assume common catalytic access for the plain and processed "
        "forms. Collapse rapid binding into competition for free sites."
    )
    plain: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gmp: Stock = reads_amount(U)
    cdp: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    accessible = parameter(0.5, within=(0, 1))
    udp_half = parameter(1 * U, within=(0.001, 1000))
    udp_turnover = parameter(1 / T, nonnegative=True)
    gdp_half = parameter(1 * U, within=(0.001, 1000))
    gdp_turnover = parameter(1 / T, nonnegative=True)
    cdp_half = parameter(1 * U, within=(0.001, 1000))
    cdp_turnover = parameter(1 / T, nonnegative=True)
    _sites = accessible * (plain + processed)
    _udp = udp / udp_half
    _gdp = gdp / gdp_half
    _cdp = cdp / cdp_half
    _free = _sites / (1 + _udp + _gdp + _cdp)
    # RHEA:64876
    hydrolyze_udp = cycle(
        rate=udp_turnover * _free * _udp,
        per_cycle=[move(1, udp, ump), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:22156
    hydrolyze_gdp = cycle(
        rate=gdp_turnover * _free * _gdp,
        per_cycle=[move(1, gdp, gmp), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:64880
    hydrolyze_cdp = cycle(
        rate=cdp_turnover * _free * _cdp,
        per_cycle=[move(1, cdp, cmp), form(1, phosphate)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    LuminalNucleotideHydrolysis(
        plain=client.plain, processed=client.processed,
        udp=udp,
        ump=ump,
        gdp=gdp,
        gmp=gmp,
        cdp=cdp,
        cmp=cmp,
        phosphate=phosphate,
    ).named("met_entpd4_golgi"),
)
start: dict[Stock, Quantity] = {}

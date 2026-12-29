"""Calcium-dependent recruitment of GluA2 recycling endosomes in spines.

Compare local surface recovery and PICK1 retention at fixed DNM3 entry
as calcium varies. Loaded holds one motor, receptor, Rab11A-GTP and
FIP2 site. Return intact Rab to the AATK-accessible pool on delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_dnm3 import internal, local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SpineMobilization(Component):
    source = (
        "Q9ULV0 PMID 18984164 hippocampal neurons, calcium-dependent "
        "MyoVb and Rab11-FIP2 recruitment of recycling endosomes. "
        "Apply to GluA2-containing AMPARs. Assume rapid motor activation "
        "at 1 U calcium midpoint and permissive light chains. Borrow "
        "DNM3 unit encounters and 2 T dissociation. One effective ATP "
        "per filament-dependent trip as for MYO1C. Assume rapid fusion "
        "after delivery, alongside basal local recycling."
    )
    motor: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    fip: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    trip = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=binding * switch * fip, per_cycle=[move(1, fip, adaptor), spend(1, switch)])
    detach = cycle(rate=off * adaptor, per_cycle=[move(1, adaptor, fip), form(1, switch)])
    load = cycle(rate=capture * motor * adaptor * receptor * ca / (half + ca),
                 per_cycle=[move(1, receptor, loaded), spend(1, motor), spend(1, adaptor)])
    deliver = cycle(rate=trip * loaded * track * atp,
                    per_cycle=[move(1, loaded, surface), form(1, motor), form(1, switch), form(1, fip),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


motor, fip, adaptor, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "spine_myo5b", "free_rab11fip2", "rab11a_fip2", "myo5b_rab11a_fip2_glua2"))
parts: tuple[Component, ...] = (
    Access(pool=adaptor).named("rab11a_fip2_access"),
    Access(pool=motor).named("spine_myo5b_access"),
    SpineMobilization(motor=motor, ca=calcium, switch=rab, fip=fip, adaptor=adaptor, receptor=internal,
                      loaded=loaded, track=filament, surface=local, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="Optional neuronal motor pulse."),
    degradation(motor, 0.1 / T, source="Borrow MYO1C free lifetime. Hepatocyte totals do not set spine rates."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

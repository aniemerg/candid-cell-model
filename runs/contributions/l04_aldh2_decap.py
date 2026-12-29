"""Resolve cap loss between late shortening and XRN1.

R-HSA-429860. LSM1-7 remains on the RNA through cap loss, returning
on XRN1 digestion. Model one exchangeable DCP1A per complex, with
one EDC4 docking unit and one DCP2 per activated intermediate.
PMID 24510189 supports scaffold-assisted activation in human cells.
Resolve this assisted cohort only. Assume concerted capture, one T
hydrolysis at the former unit enzyme rate and return of both proteins.
At matched short RNA vary EDC4 for XRN1 entry and free DCP2. A stalled handoff retains DCP1A from PNRC2 and
ZFP36L1. Count one short ALDH2 body, 12 tail residues and one ring
in each intermediate. Only the decapped form lacks its cap. Compete
with DIS3L at the existing inactive pool before LSM binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_dcp2 as decay, l04_dis3l as reverse, l04_pnrc2 as bridge
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ALDH2Fate(Component):
    source = (
        "Assume LSM commitment at the earlier 0.5/T bulk hazard scaled "
        "by the non-DIS3L fraction and ring availability. Use 1 T per "
        "unit DCP1A as for PNRC2 and the common DCP2 turnover."
    )
    inactive: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    decapped: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    commit = cycle(
        rate=(1 - reverse.route.fraction) * capture * inactive * ring,
        per_cycle=[spend(1, inactive), spend(1, ring), form(1, capped)],
    )
    recruit = cycle(rate=binding * capped * adaptor,
                    per_cycle=[spend(1, capped), spend(1, adaptor), form(1, docked)])
    activate = cycle(
        rate=decay.decapping.activity * enzyme * docked * scaffold / (1 * U),
        per_cycle=[move(1, docked, activated), spend(1, enzyme), spend(1, scaffold)],
    )
    decap = cycle(
        rate=decay.decapping.activity * (1 * U) * activated,
        per_cycle=[move(1, activated, decapped), form(1, adaptor), form(1, released),
                   form(1, enzyme), form(1, scaffold)],
        publish_extent=True,
    )


capped = cell.stock(cytosol, "lsm1_7_capped_aldh2", U)
docked = cell.stock(cytosol, "dcp1a_lsm1_7_capped_aldh2", U)
edc4 = cell.stock(cytosol, "available_edc4", U)
activated = cell.stock(cytosol, "edc4_dcp2_dcp1a_lsm_aldh2", U)
parts: tuple[Component, ...] = (
    Access(pool=decay.dcp2).named("edc4_dcp2_access"),
    ALDH2Fate(scaffold=edc4, activated=activated,
              inactive=tr.aldh2_inactive, ring=decay.lsm, capped=capped, adaptor=bridge.dcp1a,
              docked=docked, enzyme=decay.dcp2, decapped=decay.aldh, released=decay.cap),
)
start: dict[Stock, Quantity] = {edc4: 1 * U, activated: 0 * U, capped: 0 * U, docked: 0 * U}


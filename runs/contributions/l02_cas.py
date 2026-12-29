"""Redistribution of a short pulse of phosphorylation-competent adhesion partners.

R03 CPX-12912 Description and Complex properties, ECO:0005547. Use already
phosphorylated BCAR1 throughout. One Q8N5H7 per P56945, one effective CRK
binding set per complex (P46108(0) leaves the CRK copy count unresolved).
The two pools are on the cytosolic side. No new protein synthesis, loss or
phosphate exchange during this limited redistribution comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_ipp import bridged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CasRecruitment(Component):
    source = (
        "PMID 24928898, FRAP in migrating cells supports displacement of "
        "phosphorylated Cas from adhesions under actomyosin contraction. "
        "Assume release also separates the other two partners. Use IPP bridges "
        "as a proxy for adhesion abundance, without binding or consuming IPP. "
        "Neither direct IPP interaction nor ternary assembly order is inferred."
    )
    bridges: Stock = reads_amount(U)
    cas: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    crk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    # Equal recruitment and exit fluxes at 1 U of each pool. Assume a 2 T
    # residence time including sustained contractility, half a reference run.
    recruitment = parameter(0.5 / (U * U * U * T), nonnegative=True)
    displacement = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=recruitment * bridges * cas * adaptor * crk,
        per_cycle=[spend(1, cas), spend(1, adaptor), spend(1, crk), form(1, local)],
        publish_extent=True,
    )
    disperse = cycle(
        rate=displacement * local,
        per_cycle=[spend(1, local), form(1, cas), form(1, adaptor), form(1, crk)],
        publish_extent=True,
    )


cas = cell.stock(cytosol, "mobile_phospho_bcar1", U)
adaptor = cell.stock(cytosol, "mobile_sh2d3c", U)
crk = cell.stock(cytosol, "mobile_crk_sets", U)
local = cell.stock(cytosol, "adhesion_cpx12912", U)
recruitment = CasRecruitment(bridges=bridged, cas=cas, adaptor=adaptor, crk=crk, local=local)
# The assembled complex gained a second consumer: l02b_ptprf_bcar1 has
# surface LAR dephosphorylate the assembled Cas and release the complex
# (PMID 10320483). It gets the one finite proportional ceiling of its
# owner here, so spontaneous dispersal and LAR stripping share it.
parts: tuple[Component, ...] = (recruitment, Access(pool=local).named("l02_adhesion_cpx12912_access"))
# Compare equal supplied partners with and without an IPP pulse at fixed
# filament input. Each free partner plus local remains 1 U by construction.
start: dict[Stock, Quantity] = {cas: 1 * U, adaptor: 1 * U, crk: 1 * U, local: 0 * U}

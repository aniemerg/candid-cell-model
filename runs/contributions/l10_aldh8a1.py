"""At fixed ACMS pulse, ACMSD competes with spontaneous quinolinate
formation feeding QPRT. Downstream, increasing ALDH8A1 draws NAD+
from LDH and diverts aminomuconate semialdehyde from picolinate.
Track seven carbons as quinolinate or a C6 product plus one CO2.
One NADH per oxidation. Buffer water, protons and catalytic metals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_qprt import acid, gas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KynureninePartition(Component):
    source = (
        "Q9H2A2 RHEA:14469 PMID 29703752 human ALDH8A1. Use "
        "2-AMS rather than retinal. Human ACMSD I Km 6.5 micromolar "
        "(PMID 17288562) with assumed 10 micromolar/U. Neglect "
        "feedback on this dilute pulse. Set both spontaneous closures "
        "at 0.5/T and enzymatic requests near 1 U/T at unit stocks "
        "to resolve competition, without seconds-to-T calibration."
    )
    decarboxylase: Stock = reads_amount(U)
    dehydrogenase: Stock = reads_amount(U)
    acms: Stock = reads_amount(U)
    ams: Stock = reads_amount(U)
    quinolinate: Stock = reads_amount(U)
    picolinate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    km = parameter(0.65 * U, within=(0.001, 1000))
    maximum = parameter(1.65 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ring7 = parameter(0.5 / T, nonnegative=True)
    ring6 = parameter(0.5 / T, nonnegative=True)
    close_acms = cycle(rate=ring7 * acms, per_cycle=[move(1, acms, quinolinate)], publish_extent=True)
    divert = cycle(rate=maximum * decarboxylase * acms / (km + acms),
                   per_cycle=[spend(1, acms), form(1, ams), form(1, co2)], publish_extent=True)
    close_ams = cycle(rate=ring6 * ams, per_cycle=[move(1, ams, picolinate)], publish_extent=True)
    oxidize = cycle(rate=activity * dehydrogenase * ams * nad,
                    per_cycle=[move(1, ams, product), move(1, nad, nadh)], publish_extent=True)


acmsd, active, acms, ams, picolinate, product = (
    cell.stock(cytosol, name, U) for name in (
        "active_acmsd", "active_aldh8a1", "aminocarboxymuconate_semialdehyde",
        "aminomuconate_semialdehyde", "picolinate", "aminomuconate_2z_4e",
    )
)
route = KynureninePartition(decarboxylase=acmsd, dehydrogenase=active, acms=acms, ams=ams,
                            quinolinate=acid, picolinate=picolinate, product=product,
                            co2=gas, nad=nad, nadh=nadh)
parts: tuple[Component, ...] = (
    route, Access(pool=acms).named("acms_access"), Access(pool=ams).named("ams_access"),
    *(part for enzyme in (active, acmsd) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced supply at 1 U."),
        degradation(enzyme, 0.05 / T, source="Assume slow loss over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {
    acmsd: 1 * U, active: 1 * U, acms: 0 * U, ams: 0 * U, picolinate: 0 * U, product: 0 * U,
}

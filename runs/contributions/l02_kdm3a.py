"""Two-step H3K9 demethylation changes competition for reader docking.

R03 Q9Y4C1 row 778378 (IDA), 778390 (nucleoplasm). PMC3873553 peptide
mass spectrometry supports JMJD1A homodimer processing me2 through me1.
Represent each removal separately, allowing the intermediate to become
available to readers. Processivity and chromatin rates remain unresolved.
Use l07_kdm4a rapid carbon exchange, buffered Fe(II) and O2, and 0.5/T
effective rate at unit active dimer and 2-oxoglutarate for both steps.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.acetylation import DockAccess
from runs.contributions import l03_bbox1 as carbon, l07_saga
from runs.contributions.l07_kdm4a import K36Loss
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class K9Loss(K36Loss):
    source = "Q9Y4C1 GO:0140683, EC 1.14.11.65. Reuse the one-methyl oxidative balance."


def reader(name: str, probe: Stock, recruited: Stock, mono_kd: float, di_kd: float) -> Component:
    class AnkyrinReader(Component):
        source = (
            "PMC2586904 Fig. 1c,d, peptide fluorescence polarization. "
            "G9a Kd for me1 and me2 was 14 and 6 µM, GLP 5 and 7 µM. "
            "Use inverse Kd weights relative to 5 µM at common dissociation. "
            "Scale recruitment as in runs.acetylation. Isolated reader probes "
            "reserve a shared docking slot without consuming marks. "
            "No inference about full-length methyltransferase assembly."
        )
        mono: Stock = reads_amount(U)
        di: Stock = reads_amount(U)
        free: Stock = reads_amount(U)
        docks: Stock = reads_amount(U)
        bound: Stock = reads_amount(U)
        mono_weight = parameter(5 / mono_kd, nonnegative=True)
        di_weight = parameter(5 / di_kd, nonnegative=True)
        association = parameter(1 / (U * U * T), nonnegative=True)
        dissociation = parameter(0.5 / T, nonnegative=True)
        recruit = cycle(
            rate=association * free * docks * (mono_weight * mono + di_weight * di),
            per_cycle=[spend(1, free), spend(1, docks), form(1, bound)],
        )
        release = cycle(
            rate=dissociation * bound,
            per_cycle=[spend(1, bound), form(1, free), form(1, docks)],
        )


    return AnkyrinReader(mono=me1, di=me2, free=probe, docks=docks, bound=recruited).named(name)


active = cell.stock(nucleus, "active_kdm3a_dimer", U)
me2 = cell.stock(nucleus, "h3k9_me2", U)
me1 = cell.stock(nucleus, "h3k9_me1", U)
released = cell.stock(nucleus, "kdm3a_formaldehyde", U)
docks = cell.stock(nucleus, "k9_docking_sites", U)
g9a = cell.stock(nucleus, "g9a_ankyrin_probe", U)
glp = cell.stock(nucleus, "glp_ankyrin_probe", U)
g9a_bound = cell.stock(nucleus, "g9a_ankyrin_recruited", U)
glp_bound = cell.stock(nucleus, "glp_ankyrin_recruited", U)


def step(substrate: Stock, product: Stock) -> K9Loss:
    return K9Loss(enzyme=active, substrate=substrate, product=product, keto=carbon.keto,
                  succinate=carbon.succinate, gas=carbon.gas, released=released).named(
        "remove_" + substrate.key.replace(".", "_")
    )


first = step(me2, me1)
second = step(me1, l07_saga.k9_free)
parts: tuple[Component, ...] = (
    first, second,
    synthesis(active, 0.25 * U / T, source="Assume steady nuclear assembly at 1 U."),
    degradation(active, 0.25 / T, source="Borrow the illustrative KDM4A 4 T lifetime."),
    DockAccess(docks=docks).named("k9_reader_access"),
    reader("g9a_probe", g9a, g9a_bound, 14, 6),
    reader("glp_probe", glp, glp_bound, 5, 7),
)
# Move 1 U from k9_free to me2 and compare probe recruitment with and
# without first-step activity. Track me2 + me1 + k9_free + k9_ac, and
# 2*me2 + me1 + formaldehyde separately. No added methyl pulse by default.
start: dict[Stock, Quantity] = {
    active: 1 * U, me2: 0 * U, me1: 0 * U, released: 0 * U,
    docks: 1 * U, g9a: 1 * U, glp: 1 * U, g9a_bound: 0 * U, glp_bound: 0 * U,
}

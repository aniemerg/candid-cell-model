"""K9 and K36 methyl states compete for the same nuclear KDM4B.

O94953 RHEA:60200. PMID 21914792, catalytic domains on human H3
peptides, supports both K9 and less efficient K36 removal by KDM4B.
Track the two successive oxidative steps at each position. Admit only
free positions. Reader-bound K9 and explicitly linked states remain
separate. No explicit K36 occupancy is required by the DNMT reporters.

Compare 0 and 0.5 U free K9me3 taken out of K9-free at fixed K36me3
and 0.5 U enzyme. Follow DNMT3A versus DNMT3B docking as K36me2
appears and disappears. Each position total is conserved independently,
and the four extents together count formaldehyde, CO2, succinate and
2-oxoglutarate use. Buffer oxygen and Fe(II) with rapid carbon exchange.

UPF-P40926-O94953. L-2-hydroxyglutarate, made by MDH2 from
2-oxoglutarate when matrix NADH is high, competes with 2-oxoglutarate
at KDM4A, KDM4B and KDM4C and so holds repressive methyl marks in
place (UniProt P40926 function, PMIDs 28263965 and 42162436). The
shared L-2-hydroxyglutarate of l08_nadc3 now slows every step here.
l03_l2hg_exchange lets the matrix product of l03_mdh2_side reach it.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions import l03_bbox1 as carbon, l07_kdm4a as k36
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_setdb2 import me3
from runs.contributions.l08_nadc3 import l2hg
from runs.nuclear_inventory import cell, nucleus


class DualDemethylase(Component):
    source = (
        "PMC3308871. Use the KDM4D illustrative twofold tri preference "
        "and 0.5/T ceiling at 1 U ketoacid. Assume threefold lower K36 "
        "encounter weights for the qualitative substrate ordering. "
        "Either 2-hydroxyglutarate enantiomer inhibits purified KDM4A "
        "with IC50 near 25 micromolar (Chowdhury et al. 2011, EMBO Rep "
        "12:463), borrowed for KDM4B. With the ketoacid term linear, "
        "competition reduces to Ki/(Ki + inhibitor). Assume Ki of 1 U, "
        "the ketoacid reference amount; U is not mapped to micromolar. "
        "The inhibitor is read and not consumed."
    )
    enzyme: Stock = reads_amount(U)
    tri9: Stock = reads_amount(U)
    di9: Stock = reads_amount(U)
    mono9: Stock = reads_amount(U)
    tri36: Stock = reads_amount(U)
    di36: Stock = reads_amount(U)
    mono36: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    relative = parameter(1 / 3, nonnegative=True)
    ki = parameter(1 * U, within=(0.001, 1000))
    _nine = (2 * tri9 + di9) / (1 * U)
    _thirty_six = relative * (2 * tri36 + di36) / (1 * U)
    _scale = activity * enzyme * keto / (1 + _nine + _thirty_six) / (1 * U) * ki / (ki + inhibitor)
    k9_first = cycle(
        rate=2 * _scale * tri9,
        per_cycle=[move(1, tri9, di9), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    k9_second = cycle(
        rate=_scale * di9,
        per_cycle=[move(1, di9, mono9), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    k36_first = cycle(
        rate=2 * _scale * relative * tri36,
        per_cycle=[move(1, tri36, di36), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )
    k36_second = cycle(
        rate=_scale * relative * di36,
        per_cycle=[move(1, di36, mono36), move(1, keto, succinate), form(1, gas), form(1, carbon)],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "active_kdm4b", U)
released = cell.stock(nucleus, "kdm4b_formaldehyde", U)
start: dict[Stock, Quantity] = {enzyme: 0 * U, released: 0 * U}
erase = DualDemethylase(
    enzyme=enzyme, tri9=me3, di9=me2, mono9=me1, tri36=k36.me3, di36=k36.me2, mono36=k36.me1,
    keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, carbon=released,
    inhibitor=l2hg,
)
parts: tuple[Component, ...] = (
    erase, RemodelerAccess(pool=k36.me3).named("h3k36_me3_access"),
    pt.synthesis(enzyme, 0 * U / T, source="Optional active KDM4B arrival."),
    pt.degradation(enzyme, 0.25 / T, source="Borrow KDM4A 4 T effective lifetime."),
)


# KDM4B (UniProt O94953, RHEA:60200) supplies the nucleus pool read by DualDemethylase.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "KDM4B", enzyme, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

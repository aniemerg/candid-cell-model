"""Q15822 RHEA:29671. UniProt Q15822 subunit annotation,
PMIDs 18723036 and 24467848. Two alpha2/beta2 pairs plus
beta2 yield a high-sensitivity receptor. Adding alpha2 instead
yields the lower-sensitivity 3:2 form. Reuse the two-site gate
as an effective approximation for both subtypes.

Vary free chains at fixed total input and external acetylcholine.
Compare calcium entry and sodium pump burden. Count one alpha and
one beta per pair, the subtype-specific chains per receptor, and
two ligands per open pentamer. Short closed assembly pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_chrna5 import NeuronalPentamer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.contributions.l11_chrne import CationCurrent, ligand
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaBetaPair(Component):
    source = "Assume 1 T pairing at unit partners before alternative fifth-subunit incorporation."
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * alpha * beta,
                 per_cycle=[spend(1, alpha), spend(1, beta), form(1, pair)])


class LowerSensitivity(NeuronalPentamer):
    source = (
        "Assume a twofold higher ACh midpoint by reducing the effective "
        "two-ligand opening coefficient fourfold. Keep assembly, closing "
        "and permeabilities equal to isolate sensitivity."
    )
    opening = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=opening * NeuronalPentamer.closed * NeuronalPentamer.ach * NeuronalPentamer.ach,
                 per_cycle=[spend(1, NeuronalPentamer.closed), spend(2, NeuronalPentamer.ach),
                            form(1, NeuronalPentamer.opened)])


alpha, beta, pair, hs, hs_open, ls, ls_open = (
    cell.stock(cytosol, name, U) for name in (
        "available_chrna2", "available_chrnb2", "chrna2_chrnb2_pair",
        "a2b2_hs_closed", "a2b2_hs_open", "a2b2_ls_closed", "a2b2_ls_open",
    )
)
high = NeuronalPentamer(pair=pair, accessory=beta, closed=hs, opened=hs_open,
                        ach=ligand, ca_i=calcium, ca_o=bath).named("a2b2_high")
low = LowerSensitivity(pair=pair, accessory=alpha, closed=ls, opened=ls_open,
                       ach=ligand, ca_i=calcium, ca_o=bath)
parts: tuple[Component, ...] = (
    AlphaBetaPair(alpha=alpha, beta=beta, pair=pair), high, low,
    *(Access(pool=s).named(name) for s, name in (
        (alpha, "chrna2_access"), (beta, "chrnb2_access"), (pair, "a2b2_pair_access"))),
    *(CationCurrent(opened=s, na_i=sodium_in, na_o=sodium_out, k_i=potassium_in,
                    k_o=potassium_out).named(name)
      for s, name in ((hs_open, "a2b2_high_current"), (ls_open, "a2b2_low_current"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, beta, pair, hs, hs_open, ls, ls_open)}

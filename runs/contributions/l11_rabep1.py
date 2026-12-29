"""Rab4A recruits the existing Rabex5-Rabaptin5 GEF to endosomes.

Supply uncoated Rab5-negative membrane separately from the AP2 and
macropinocytic inputs. Compare MCC recruitment and KIF3 engagement at
fixed Rab4A, varying GEF binding. Count docked once in both Rab4A-GTP
and GEF totals. Each added early membrane carries one Rab5-GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_mcc import early
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gapvd1 import rab
from runs.contributions.l11_rab4a import rab as rab4
from runs.contributions.l11_tbc1d3 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab4Recruitment(Component):
    source = (
        "Q15276 PMID 26430212 Rab4/Rabex5-dependent endosome recruitment, "
        "PMID 8521472 Rab5-dependent fusion. Assume sufficient ubiquitinated "
        "cargo and one effective Rab4 site per GEF complex. Keep recruited "
        "GEF protected until dissociation. Borrow TBC1D3 binding, residence "
        "and Rab5 exchange scales at unit stocks. Exchange commits the "
        "uncoated patch to rapid fusion. No new Rabex synthesis."
    )
    switch: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * U * T), nonnegative=True)
    recruit = cycle(rate=association * switch * enzyme,
                    per_cycle=[move(1, enzyme, bound), spend(1, switch)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, enzyme), form(1, switch)])
    activate = cycle(rate=exchange * bound * substrate * membrane * donor,
                     per_cycle=[move(1, membrane, target), spend(1, substrate), move(1, donor, displaced)],
                     publish_extent=True)


docked = cell.stock(cytosol, "rab4a_rabaptin5_rabex5", U)
patch = cell.stock(cytosol, "uncoated_rab5_negative_membrane", U)
parts: tuple[Component, ...] = (
    Rab4Recruitment(switch=rab4, enzyme=gef, bound=docked, substrate=rab, membrane=patch,
                    donor=gtp, displaced=gdp, target=early),
)
start: dict[Stock, Quantity] = {docked: 0 * U, patch: 0 * U}

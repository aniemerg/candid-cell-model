"""NSF extracts SEC22B from the ER cis complex after p24 delivery.

At equal p24 pulses compare BET1 assembly and repeated COPI budding
with different ER alpha-SNAP supplies. Count each cis and particle
with one Q trio and SEC22B. Particle also retains NSF and a SNAP set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_bet1 import sec22b
from runs.contributions.l11_cog import nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ERDisassembly(Component):
    source = (
        "R-HSA-6811422 PMID 18834646 mammalian STX18-BNIP1-USE1-SEC22B. "
        "Use one stable ER Q trio and one NAPA coat equivalent per "
        "NSF hexamer. Borrow TGN 20S assembly and one pooled ATP "
        "round per reset at unit inputs (PMID 25814585). Rapid local "
        "Q re-pairing, water buffered. Hepatocyte totals and lifetimes "
        "cannot set available ER fraction or T. Reuse shared NSF supply."
    )
    enzyme: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    vesicular: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=association * enzyme * adaptor * substrate,
                    per_cycle=[move(1, substrate, particle), spend(1, enzyme), spend(1, adaptor)])
    reset = cycle(rate=turnover * particle * atp,
                  per_cycle=[move(1, particle, target), form(1, vesicular), form(1, enzyme),
                             form(1, adaptor), move(1, atp, adp), form(1, pi)], publish_extent=True)


ready, cis, coat, particle = (
    cell.stock(cytosol, name, U) for name in (
        "er_stx18_bnip1_use1", "er_cis_stx18_bnip1_use1_sec22b", "er_napa_coats", "er_20s_particle",
    )
)
parts: tuple[Component, ...] = (
    ERDisassembly(enzyme=nsf, adaptor=coat, substrate=cis, particle=particle, target=ready,
                  vesicular=sec22b, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {ready: 1 * U, cis: 0 * U, coat: 1 * U, particle: 0 * U}

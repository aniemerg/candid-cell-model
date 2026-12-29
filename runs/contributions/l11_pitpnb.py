"""PI/PC exchange supports replenishment of Golgi PI4P for OSBP.

At fixed ER PI and ARF1 compare sterol transport and Golgi PC use by
SGMS1. Each round trades one PC for PI, then PI4KB spends one ATP.
Track PI backbone through Golgi SAC1 or OSBP and ER SAC1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pitpna import er_pc, er_pi
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_arf1 import active
from runs.contributions.l11_osbp import pip
from runs.contributions.l11_sacm1l import product as golgi_pi
from runs.contributions.l12_osbp import pc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiPiSupply(Component):
    source = (
        "P48739 RHEA:38571 PMC2848114 HeLa Golgi traffic requires both "
        "PI and PC transfer. Assume paired reversible exchange in the "
        "rapid shuttle limit with equal effective areas. PMID 10559940 "
        "ARF-dependent Golgi PI4Kbeta recruitment. Assume unit ARF1 half "
        "response and buffered Mg. Borrow PITPNA 1/T turnover at unit "
        "inputs and 2/T lipid access. No enforced coupling to COPI."
    )
    shuttle: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    pi_er: Stock = reads_amount(U)
    pc_er: Stock = reads_amount(U)
    pi_g: Stock = reads_amount(U)
    pc_g: Stock = reads_amount(U)
    pip_g: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    catalysis = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pi_g, capacity=ceiling * pi_g, grant=proportional)
    deliver = cycle(rate=exchange * shuttle * pi_er * pc_g,
                    per_cycle=[move(1, pi_er, pi_g), move(1, pc_g, pc_er)], publish_extent=True)
    return_pi = cycle(rate=exchange * shuttle * pi_g * pc_er,
                      per_cycle=[move(1, pi_g, pi_er), move(1, pc_er, pc_g)], publish_extent=True)
    mark = cycle(rate=catalysis * kinase * pi_g * atp * arf / (1 * U + arf),
                 per_cycle=[move(1, pi_g, pip_g), move(1, atp, adp)], publish_extent=True)


shuttle = cell.stock(cytosol, "active_pitpnb", U)
kinase = cell.stock(cytosol, "recruitable_pi4kb", U)
parts: tuple[Component, ...] = (
    GolgiPiSupply(shuttle=shuttle, kinase=kinase, arf=active, pi_er=er_pi, pc_er=er_pc,
                  pi_g=golgi_pi, pc_g=pc, pip_g=pip, atp=atp_c, adp=adp_c),
    *(part for protein in (shuttle, kinase) for part in (
        synthesis(protein, 0 * U / T, source="Optional Golgi replenishment pulse."),
        degradation(protein, 0.1 / T, source="Assume 10 T lifetime as for SAC1."),
    )),
)
start: dict[Stock, Quantity] = {shuttle: 0 * U, kinase: 0 * U}

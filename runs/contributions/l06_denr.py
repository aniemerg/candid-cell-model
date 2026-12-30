"""Compare limiting DENR at matched stop and MCTS1 pulses.
60S can reach the shared reserve before 40S. Count each split once
toward spare 60S and once toward loaded plus recycled small subunits.
Only explicitly supplied termination complexes enter this route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l06_abce1 as rescue, l05_processome as ss
from runs.contributions.l06_erf3 import post, both
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l09_turnover import Access


class PostTermination(Component):
    source = (
        "Pisarev et al., Mol Cell 2010 S1097276509009691 supports ABCE1 "
        "splitting after ordinary termination. Borrow the vacant80s "
        "effective ATP debit and splitting rate, pooling eRF1 departure. "
        "O43583 and PMID 20713520 support MCTS1/DENR recycling of 40S. "
        "Assume a closed factor pulse with one of each per active pair, "
        "1 U dissociation scale, 1 T assembly and release times at unit "
        "pools. Lump tRNA and mRNA release, preserving both as untyped "
        "products. No reinitiation probability inferred."
    )
    terminated: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    erf1: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    denr: Stock = reads_amount(U)
    mcts1: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    clearance = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=rescue.rescue.binding * enzyme * atp * terminated,
                  per_cycle=[move(1, terminated, loaded), form(1, large), form(1, erf1),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    assemble = cycle(rate=binding * denr * mcts1,
                     per_cycle=[move(1, denr, pair), spend(1, mcts1)])
    detach = cycle(rate=release * pair,
                   per_cycle=[move(1, pair, denr), form(1, mcts1)])
    recycle = cycle(rate=clearance * pair * loaded,
                    per_cycle=[move(1, loaded, small), form(1, message), form(1, trna)],
                    publish_extent=True)


denr, mcts1, pair, loaded, message, trna = (
    cell.stock(cytosol, name, U) for name in (
        "free_denr", "free_mcts1", "denr_mcts1", "post_stop_40s_mrna_trna",
        "post_stop_released_mrna", "post_stop_released_deacylated_trna",
    )
)
route = PostTermination(terminated=post, enzyme=rescue.active, atp=rescue.atp_c, adp=rescue.adp_c,
                        pi=rescue.phosphate_c, erf1=both, large=ss.spare, loaded=loaded,
                        denr=denr, mcts1=mcts1, pair=pair, small=ss.mature, message=message, trna=trna)


class LigatinRecycling(Component):
    source = (
        "P41214, PMID 20713520. Ligatin promotes release of tRNA and "
        "mRNA from recycled mammalian 40S. Assume one EIF2D per "
        "occupied post-stop subunit and 1 T unit-input capture followed "
        "by a 1 T residence. Release both RNAs together, without extra "
        "GTP or a second ABCE1 split. Compare free small-subunit recovery "
        "at fixed DENR and variable EIF2D. Include the bound state in "
        "EIF2D, mRNA, tRNA and 40S totals."
    )
    substrate: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * substrate * factor,
                 per_cycle=[move(1, substrate, occupied), spend(1, factor)])
    clear = cycle(rate=release * occupied,
                  per_cycle=[move(1, occupied, small), form(1, message), form(1, trna), form(1, factor)],
                  publish_extent=True)


eif2d = cell.stock(cytosol, "free_eif2d", U)
bound = cell.stock(cytosol, "eif2d_post_stop_40s", U)
ligatin = LigatinRecycling(substrate=loaded, factor=eif2d, occupied=bound, small=ss.mature,
                           message=message, trna=trna)
parts: tuple[Component, ...] = (
    route, ligatin,
    Access(pool=loaded).named("post_stop_40s_access"),
    Access(pool=eif2d).named("eif2d_access"),
    synthesis(eif2d, 0 * U / T, source="Optional cytosolic supply."),
    degradation(eif2d, 0.05 / T, source="Borrow ABCE1 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (denr, mcts1, pair, loaded, message, trna, eif2d, bound)}


# EIF2D (UniProt P41214, GO:0003743) supplies the cytosol pool read by LigatinRecycling.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EIF2D", eif2d, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

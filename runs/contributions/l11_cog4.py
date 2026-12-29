"""Compare available BET1L for AP5 retrieval and COG fusion.

Vary Rab6A at matched retrograde carrier input. Count each reserved, SCFD1-primed
and trans state as one COG, one GTP-Rab6A and one SNARE set. Trans
also retains one retrograde vesicle. Compare available BICD2 cargo
at equal capture with varying fusion delay. Completion
returns COG and Rab6A while the consumed set becomes cis and must
pass through NSF before its BET1L can redistribute.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_cog import ready, mobile, delivered, cis, cog
from runs.contributions.l11_cog6 import bound
from runs.contributions.l11_ric1 import mobile as rab
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import synthesis, degradation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CogReservation(Component):
    source = (
        "R-HSA-6811433 PMID 18086915 COG4 interaction with Syntaxin5a "
        "supports SNARE stabilization. Assume STX5 binding can coexist "
        "with Rab6A on COG6. Reserve one compatible STX5, GOSR1, "
        "doubly prenylated YKT6 and BET1L capacity set before carrier "
        "arrival, without requiring direct contact with every chain. "
        "R-HSA-8847635 separate trans pairing on vesicle capture "
        "from subsequent cis conversion at membrane merger. Borrow "
        "COG 1 T unit capture and 1 T fusion delay, assuming stable "
        "pairing and retention of the tether until fusion. Assume 2 T "
        "reservation, 1 T binding and two pools/T access. Use existing "
        "complex counts, as total hepatocyte protein measurements omit "
        "the compatible fraction."
    )
    # Q8WVM8 PMID 19536132 Sly1 and STX5 bind distinct COG4 sites.
    # Assume one Sly1 after reservation, released on trans pairing.
    # Use the same 1/(U T) contact and 0.5/T escape as STX5.
    sly: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    reserved: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    trans: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    cog: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(reserved, capacity=limit * reserved, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    merger = parameter(1 / T, nonnegative=True)
    reserve = cycle(rate=binding * tether * ready,
                    per_cycle=[move(1, tether, reserved), spend(1, ready)])
    leave = cycle(rate=release * reserved,
                  per_cycle=[move(1, reserved, tether), form(1, ready)])
    prepare = cycle(rate=binding * reserved * sly,
                    per_cycle=[move(1, reserved, primed), spend(1, sly)])
    abort = cycle(rate=release * primed,
                  per_cycle=[move(1, primed, reserved), form(1, sly)])
    pair = cycle(rate=transit * primed * mobile,
                 per_cycle=[move(1, primed, trans), spend(1, mobile), form(1, sly)], publish_extent=True)
    fuse = cycle(rate=merger * trans,
                 per_cycle=[move(1, trans, cis), form(1, delivered),
                            form(1, cog), form(1, rab)], publish_extent=True)


sly = cell.stock(cytosol, "golgi_scfd1", U)
primed = cell.stock(cytosol, "scfd1_cog_rab6a_stx5", U)
reserved = cell.stock(cytosol, "cog_rab6a_stx5_reserved_set", U)
trans = cell.stock(cytosol, "cog_rab6a_trans_snare_vesicle", U)
parts: tuple[Component, ...] = (
    Access(pool=primed).named("scfd1_primed_access"),
    Access(pool=sly).named("scfd1_free_access"),
    synthesis(sly, 0.05 * U / T, source="Assume one available SCFD1 per unit reference pool."),
    degradation(sly, 0.05 / T, source="Assume 20 T residence vs 2 T binding. PMID 29449567 "
                "Data 2 row 4234 hepatocyte half-lives 80.33/77.354 h do not set T."),
    CogReservation(sly=sly, primed=primed, tether=bound, ready=ready, reserved=reserved, mobile=mobile,
                   trans=trans, delivered=delivered, cis=cis, cog=cog, rab=rab),
)
start: dict[Stock, Quantity] = {sly: 1 * U, primed: 0 * U, reserved: 0 * U, trans: 0 * U}


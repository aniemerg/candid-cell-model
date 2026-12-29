"""Q8WU20, PMIDs 10092678 and 15488758. FRS2 and SHC1
PTB domains compete at the NGF-activated TrkA Shc site. Count
one exposed opportunity per preactivated receptor pair. One
additional adaptor phosphotyrosine supports GRB2:SOS1 docking.
Retain Y785 access to PLCG1 and the effective GAB1 route throughout.

Compare IRS1 recruitment and HRAS-GTP at fixed active TrkA and
soluble GRB2:SOS1 while changing FRS2. Count each occupied pair
in receptor and adapter totals. The loaded form holds one further
phosphate and one GRB2:SOS1 equivalent until membrane handoff.
No assumed distinction between durations of downstream responses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_ntrk1 as trk, l09_pik3r1 as gab
from runs.contributions.l07_egfr_mek2 import soluble, gef, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrkAdaptor(Component):
    source = (
        "Assume equal PTB access at l05_fgfr1 encounter and "
        "escape scales. Use rapid GRB2 binding upon transfer and "
        "1 T effective phosphatase reset as in l07_egfr_mek2. "
        "Use the original GAB1 coefficient at low occupancy."
    )
    receptor: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    gab1: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * adapter,
                 per_cycle=[move(1, receptor, attached), spend(1, adapter)])
    off = cycle(rate=escape * attached, per_cycle=[move(1, attached, receptor), form(1, adapter)])
    recruit = cycle(rate=transfer * attached * cargo * atp,
                    per_cycle=[move(1, attached, loaded), spend(1, cargo), move(1, atp, adp)])
    handoff = cycle(rate=reset * loaded, per_cycle=[move(1, loaded, attached),
                    form(1, delivered), form(1, pi)], publish_extent=True)
    parallel = cycle(rate=transfer * (attached + loaded) * gab1 * atp,
                     per_cycle=[move(1, gab1, marked), move(1, atp, adp)])


def branch(label):
    adapter, attached, loaded = states = tuple(
        cell.stock(cytosol, key, U) for key in (
            "available_" + label, "trka_" + label, "trka_" + label + "_py_grb2_sos1",
        )
    )
    return states, (
        TrkAdaptor(receptor=trk.receptor, adapter=adapter, attached=attached, loaded=loaded,
                   cargo=soluble, delivered=gef, gab1=gab.adaptor, marked=gab.site,
                   atp=trk.atp_c, adp=trk.adp_c, pi=phosphate_c).named("trka_" + label + "_relay"),
        *(trk.TrkATransfer(receptor=r, plc=trk.free, marked=trk.product, atp=trk.atp_c, adp=trk.adp_c)
          .named("trka_" + label + "_plc_" + name) for name, r in (("ptb", attached), ("grb", loaded))),
        Access(pool=attached).named("trka_" + label + "_access"),
        Access(pool=adapter).named(label + "_free_access"),
        synthesis(adapter, 0 * U / T, source="Optional competent adapter input."),
        degradation(adapter, 0.1 / T, source="Assume free lifetime matches active TrkA."),
    )


frs, first = branch("frs2")
shc, second = branch("shc1")
parts: tuple[Component, ...] = (*first, *second, Access(pool=trk.receptor).named("trka_ptb_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (*frs, *shc)}

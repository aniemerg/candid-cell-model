"""R-HSA-2248891, PMIDs 2960521 and 1352293. Route part of the
formylglycine ARSA cohort to CD-MPR. Set the l06_arsa_er lumped
arrival rate and l09_arsa mature input to zero for exclusive
receptor dependence. A single pulse can supply both sorting routes
without double counting. Follow sulfatide cleavage and GALC flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_arsa_er import ready
from runs.contributions.l09_arsa import active
from runs.contributions.l09_turnover import Access
from runs.contributions import l11_rin3 as rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArsaSorting(Component):
    source = (
        "Assume rapid M6P exposure on arrival at the TGN after 1 T. "
        "Borrow l11_rin3 unit capture, 2 T escape and one Rab31 reset "
        "per occupied receptor transit. Return endosomal receptor to "
        "l09_m6pr. Lump cargo release and lysosomal maturation over 1 T."
    )
    precursor: Stock = reads_amount(U)
    tgn: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtpase: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    sorting = parameter(1 / (U * T), nonnegative=True)
    process = flow(source=precursor, target=tgn, rate=transit * precursor)
    load = cycle(rate=binding * receptor * tgn, per_cycle=[move(1, receptor, loaded), spend(1, tgn)])
    escape = cycle(rate=off * loaded, per_cycle=[move(1, loaded, receptor), form(1, tgn)])
    deliver = cycle(rate=sorting * loaded * gtpase,
                    per_cycle=[move(1, loaded, arrived), form(1, cargo), move(1, gtpase, idle), form(1, pi)],
                    publish_extent=True)
    mature = flow(source=cargo, target=enzyme, rate=transit * cargo)


tgn, loaded, cargo = (cell.stock(cytosol, key, U) for key in (
    "tgn_m6p_arsa", "cd_mpr_arsa", "endosomal_arsa"))
parts: tuple[Component, ...] = (
    Access(pool=ready).named("activated_arsa_access"),
    Access(pool=rab.receptor).named("tgn_cd_mpr_access"),
    Access(pool=loaded).named("cd_mpr_arsa_access"),
    ArsaSorting(precursor=ready, tgn=tgn, receptor=rab.receptor, loaded=loaded,
                gtpase=rab.active, idle=rab.inactive, pi=rab.phosphate_c, arrived=rab.arrived,
                cargo=cargo, enzyme=active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tgn, loaded, cargo)}

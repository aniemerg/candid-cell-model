"""Conditional mother centriole pulse. Compare endosomal EHD1 and
NPHP5 gate availability across MICAL-L1 inputs. Count one gamma
tubulin equivalent per localized adapter, one EHD1 per loaded unit,
and exactly one CEP290 site per cap removed by either route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_brsk1 import gamma
from runs.contributions.l08_atp8a1 import mobile
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_nphp5 import sites
from runs.contributions import l12_cp110 as cap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotherEhd(Component):
    source = (
        "PMID 31615969, MICAL-L1 binds gamma tubulin and recruits EHD1 "
        "for ciliogenesis. Assume exchangeable gamma available locally "
        "and one effective adapter per site. Borrow l08_atp8a1 1 T "
        "association at unit partners and 1 T release. Assume EHD1 "
        "membrane remodeling boosts existing MARK4-supported clearance "
        "by one basal rate at unit loaded complex and ATP. Charge one "
        "ATP per extra clearance, without direct MPP9 catalysis by EHD1."
    )
    adapter: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    support: Stock = reads_amount(U)
    gate: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    cp110: Stock = reads_amount(U)
    cep97: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    docking = share(docked, capacity=limit * docked, grant=proportional)
    enzymes = share(enzyme, capacity=limit * enzyme, grant=proportional)
    caps = share(marked, capacity=limit * marked, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    gain = parameter(1 / (U * U), nonnegative=True)
    attach = cycle(rate=bind * adapter * anchor, per_cycle=[move(1, adapter, docked), spend(1, anchor)])
    detach = cycle(rate=release * docked, per_cycle=[move(1, docked, adapter), form(1, anchor)])
    recruit = cycle(rate=bind * enzyme * docked, per_cycle=[move(1, docked, loaded), spend(1, enzyme)])
    leave = cycle(rate=release * loaded, per_cycle=[move(1, loaded, docked), form(1, enzyme)])
    assist = cycle(rate=cap.route.removal * marked * support / (support + cap.route.half) * gain * loaded * atp,
                   per_cycle=[move(1, marked, gate), form(1, fragments), form(1, cp110),
                              form(1, cep97), move(1, atp, adp), form(1, pi)], publish_extent=True)


adapter = cell.stock(cytosol, "available_micall1", U)
docked = cell.stock(cytosol, "centriolar_gamma_micall1", U)
loaded = cell.stock(cytosol, "centriolar_gamma_micall1_ehd1", U)
parts: tuple[Component, ...] = (
    MotherEhd(adapter=adapter, anchor=gamma, docked=docked, enzyme=mobile, loaded=loaded,
              marked=cap.marked, support=cap.occupied, gate=sites, fragments=cap.fragments,
              cp110=cap.cp110, cep97=cap.cep97, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adapter, docked, loaded)}

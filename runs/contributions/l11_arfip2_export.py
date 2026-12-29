"""TGN cargo competes for ARFIP2 export sites during matrix renewal.
Count one PRKD2, ARF1-GTP, PI4P, ARFIP2 dimer and two ARL1-GTP per
platform. Compare MMP15 substrate and CDH1 shedding as ARL1 varies.
Keep pericellular MMP7 initially available for propeptide processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mmp7 import active
from runs.contributions.l02_mmp15 import precursor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arf1 import active as arf
from runs.contributions.l11_arfip2 import docked
from runs.contributions.l11_osbp import pip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ConstitutiveMmpExit(Component):
    source = (
        "PMID 26507660 PRKD2, ARL1, ARF1 and ARFIP2 in TGN MMP2/7 "
        "secretion. PMID 23695357 PI4P association. Model PRKD2 as "
        "scaffold at already recruited ARL1, one available ARF1 and "
        "one limiting lipid site, stoichiometry assumed. No direct "
        "phosphorylation assigned. Borrow unit assembly and 2 T "
        "residence. Assume one cargo/T per saturated site, equal "
        "1 U cargo midpoints, rapid carrier fusion. PMC2788844 "
        "intermolecular pro-MMP7 processing, assume permissive matrix "
        "and unit-input turnover by preexisting enzyme. Water buffered."
    )
    scaffold: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    pro2: Stock = reads_amount(U)
    pro7: Stock = reads_amount(U)
    active7: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    processing = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=assemble * scaffold * arf * docked * lipid,
                 per_cycle=[move(1, docked, platform), spend(1, scaffold), spend(1, arf), spend(1, lipid)])
    leave = cycle(rate=release * platform,
                  per_cycle=[move(1, platform, docked), form(1, scaffold), form(1, arf), form(1, lipid)])
    _rate = turnover * platform / (1 * U + two + seven)
    send2 = cycle(rate=_rate * two, per_cycle=[move(1, two, pro2)], publish_extent=True)
    send7 = cycle(rate=_rate * seven, per_cycle=[move(1, seven, pro7)], publish_extent=True)
    mature = cycle(rate=processing * active7 * pro7,
                   per_cycle=[move(1, pro7, active7), form(1, peptide)], publish_extent=True)


scaffold, platform, two, seven, pro7, peptide = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_prkd2", "prkd2_arf1_arl1_arfip2_pi4p", "tgn_pro_mmp2", "tgn_pro_mmp7",
        "pericellular_pro_mmp7", "mmp7_propeptide",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=docked).named("arfip2_release_or_export"),
    Access(pool=scaffold).named("prkd2_binding_or_loss"),
    ConstitutiveMmpExit(scaffold=scaffold, arf=arf, docked=docked, lipid=pip, platform=platform,
                        two=two, seven=seven, pro2=precursor, pro7=pro7, active7=active, peptide=peptide),
    synthesis(scaffold, 0 * U / T, source="Optional available PRKD2 pulse."),
    degradation(scaffold, 0.1 / T, source="Borrow ARFGAP1 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

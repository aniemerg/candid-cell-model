"""Thymidine released by surface NT5E can return to cytosolic dTMP.

Compare uridine delivery to UCK1 with and without the external dTMP
pulse. Count two sodium ions per imported nucleoside. TK1 spends one
ATP to restore a phosphate after CD73 released the original outside.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import ThymidineKinaseStep
from runs.contributions.l01_mthfr import dtmp
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_nt5e import dt
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConcentrativeEntry(Component):
    source = (
        "Q9HAS3 RHEA:69899. PMID 11032837 hCNT3 in oocytes supports "
        "two sodium per uptake. At NT5E bath 1 mM/U use UniProt 21.2 "
        "and 21.6 micromolar apparent thymidine and uridine Km, not "
        "the 1.7 micromolar yeast uridine estimate (PMID 15861042). "
        "Assume competition, equivalent 1 U sodium sites and 1/T "
        "saturated turnover in inward sodium mode. Voltage buffered."
    )
    active: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    dt_o: Stock = reads_amount(U)
    dt_i: Stock = reads_amount(U)
    ur_o: Stock = reads_amount(U)
    ur_i: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _t = dt_o / (0.0212 * U)
    _u = ur_o / (0.0216 * U)
    _n = na_o / (na_o + 1 * U)
    _rate = turnover * active * _n * _n / (1 + _t + _u)
    thymidine = cycle(rate=_rate * _t, per_cycle=[move(1, dt_o, dt_i), move(2, na_o, na_i)],
                      publish_extent=True)
    uridine = cycle(rate=_rate * _u, per_cycle=[move(1, ur_o, ur_i), move(2, na_o, na_i)],
                    publish_extent=True)


class ThymidineSalvage(ThymidineKinaseStep):
    source = "UniProt P04183 cytosolic TK1, EC 2.7.1.21. Assume DTYMK dilute rate and buffered Mg."


carrier, kinase, inside, bath = (
    cell.stock(cytosol, name, U) for name in
    ("surface_slc28a3", "active_tk1", "thymidine", "uridine_outside")
)
entry = ConcentrativeEntry(active=carrier, na_o=sodium_out, na_i=sodium_in,
                           dt_o=dt, dt_i=inside, ur_o=bath, ur_i=uridine)
salvage = ThymidineSalvage(enzyme=kinase, substrate=inside, product=dtmp, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    entry, salvage,
    *(part for protein in (carrier, kinase) for part in (
        synthesis(protein, 0 * U / T, source="Optional carrier and TK1-positive context."),
        degradation(protein, 0.1 / T, source="Borrow NT5E 10 T mean lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, kinase, inside, bath)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_tk1 = measured_lifetime("TK1", kinase)
parts = life_tk1.renew(parts)
start.update(life_tk1.start)

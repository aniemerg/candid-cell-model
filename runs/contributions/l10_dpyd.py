"""Hepatic reductive pyrimidine breakdown before beta-alanine release.

At matched uridine compare UPP2 reversal and UPB1 turnover across
DPYD inputs. The C4N2 skeleton stays intact through ring opening.
Each reduced ring regenerates one NADP+. UPB1 subsequently releases
one carbon and one nitrogen as CO2 and ammonium.
At low NADPH and added dihydrouracil compare DPYS ring opening
with DPYD oxidation, which returns uracil and NADPH together.
MAR04472 RHEA:58286. TYMP thymine competes with uracil and
diverts NADPH toward C5N2 ring opening. Stop before UPB1 releases
R-BAIBA. Do not merge the methylated and unmethylated products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_upp2 import uracil
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tymp import base as thymine
from runs.contributions.l12_upb1 import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UracilReduction(Component):
    source = (
        "Q12882 RHEA:18096 MAR04345 reversible pair. PMID 1512248 "
        "Table 6 purified human liver at pH 7.4, 37 C. Uracil/thymine "
        "Km 4.9/4.8 µM at 200 µM NADPH and NADPH Km 9.6/15.8 µM "
        "at 20 µM base, using 100 µM/U. Scale 1/T uracil maximum "
        "by Vmax ratio 0.7/0.6 for thymine. Assume intact flavin and "
        "iron centers and low loads below substrate inhibition. "
        "Human DPYS EC 3.5.2.2 ring "
        "opening at assumed 1 U/T for unit pools with zinc loaded and "
        "water and protons buffered. PMID 36681231 supports NADP+ "
        "competition. Assume NADP+ midpoint equal to uracil NADPH Km and "
        "independent pyrimidine binding with 1 U ring midpoint. Equal "
        "directional maxima imply a reduction quotient of 1/0.049, "
        "an assumption pending measured reverse kinetics."
    )
    enzyme: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    methyl_ring: Stock = reads_amount(U)
    methyl_open: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    _uracil = base / (0.049 * U)
    _dhu = ring / (1 * U)
    _thymine = methyl / (0.048 * U)
    _sites = turnover * enzyme / (1 + _uracil + _dhu + _thymine)
    _capacity = _sites / (0.096 * U + reduced + oxidized)
    reduce_thymine = cycle(
        rate=_sites * _thymine * (0.7 / 0.6) * reduced / (0.158 * U + reduced + oxidized),
        per_cycle=[move(1, methyl, methyl_ring), move(1, reduced, oxidized)], publish_extent=True)
    open_methyl = cycle(rate=hydrolysis * hydrolase * methyl_ring,
                        per_cycle=[move(1, methyl_ring, methyl_open)], publish_extent=True)
    reduce = cycle(rate=_capacity * reduced * _uracil,
                   per_cycle=[move(1, base, ring), move(1, reduced, oxidized)], publish_extent=True)
    oxidize = cycle(rate=_capacity * oxidized * _dhu,
                    per_cycle=[move(1, ring, base), move(1, oxidized, reduced)], publish_extent=True)
    open_ring = cycle(rate=hydrolysis * hydrolase * ring,
                      per_cycle=[move(1, ring, opened)], publish_extent=True)


dpyd = cell.stock(cytosol, "active_dpyd_sites", U)
dpys = cell.stock(cytosol, "active_dpys_sites", U)
ring = cell.stock(cytosol, "dihydrouracil", U)
dht = cell.stock(cytosol, "dihydrothymine", U)
carbamoyl = cell.stock(cytosol, "n_carbamoyl_r_beta_aminoisobutyrate", U)
route = UracilReduction(enzyme=dpyd, hydrolase=dpys, base=uracil, ring=ring,
                        methyl=thymine, methyl_ring=dht, methyl_open=carbamoyl,
                        opened=substrate, reduced=nadph, oxidized=nadp)
parts: tuple[Component, ...] = (
    route, Access(pool=uracil).named("cytosolic_uracil_access"),
    Access(pool=thymine).named("cytosolic_thymine_access"),
    Access(pool=ring).named("dihydrouracil_access"),
    *(part for enzyme in (dpyd, dpys) for part in (
        synthesis(enzyme, 0 * U / T, source="Conditional hepatic cohort only."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T active lifetime relative to 1 T turnover."),
    )),
)
start: dict[Stock, Quantity] = {dpyd: 0 * U, dpys: 0 * U, ring: 0 * U, dht: 0 * U, carbamoyl: 0 * U}

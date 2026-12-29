"""P04066 RHEA:48224, PMID 9741689. Supply a lysosome-delivered
IV(2)-alpha-Fuc-nLc4Cer pulse. The residual nLc4Cer stays luminal,
distinct from l02_b4galt3 Golgi lipid. PMC8422078 supports salvage of
released fucose via FCSK and FPGT. GDP-fucose feeds GMDS feedback and
secretory pathway donors. PMID 29449567 hepatocyte half-lives of
79.734 and 74.913 h lack a T conversion and mature-form assignment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_gmds import fucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FucoseSalvage(Component):
    source = (
        "Assume accessible terminal fucose, acidic lumen and buffered "
        "water. Borrow 1 T export delay from l09_galc with anomer "
        "equilibration implicit. Assume dilute kinetics, 1 T per "
        "catalytic stage at unit enzyme and nucleotide when required."
    )
    hydrolase: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    coupling = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=hydrolysis * hydrolase * lipid,
                    per_cycle=[move(1, lipid, residual), form(1, lumen)])
    export = flow(source=lumen, target=cyt, rate=transit * lumen)
    phosphorylate = cycle(rate=activation * kinase * cyt * atp,
                          per_cycle=[move(1, cyt, phosphate), move(1, atp, adp)])
    guanylylate = cycle(rate=coupling * transferase * phosphate * gtp,
                        per_cycle=[spend(1, phosphate), spend(1, gtp), form(1, product), form(1, ppi)])


active = cell.stock(lysosome, "mature_fuca1", U)
lipid = cell.stock(lysosome, "iv2_fuc_nlc4cer", U)
residual = cell.stock(lysosome, "nlc4cer", U)
lumen = cell.stock(lysosome, "free_l_fucose", U)
cyt = cell.stock(cytosol, "free_l_fucose", U)
phosphate = cell.stock(cytosol, "l_fucose_1_phosphate", U)
fcsk = cell.stock(cytosol, "active_fcsk", U)
fpgt = cell.stock(cytosol, "active_fpgt", U)
parts: tuple[Component, ...] = (
    FucoseSalvage(hydrolase=active, lipid=lipid, residual=residual, lumen=lumen, cyt=cyt,
                  kinase=fcsk, phosphate=phosphate, transferase=fpgt, product=fucose,
                  atp=atp_c, adp=adp_c, gtp=gtp, ppi=ppi),
    *(synthesis(s, 0.05 * U / T, source="Assume mature supply balancing 1 U active enzyme.")
      for s in (active, fcsk, fpgt)),
    *(degradation(s, 0.05 / T, source="Borrow illustrative GALC 20 T lifetime.")
      for s in (active, fcsk, fpgt)),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, fcsk: 1 * U, fpgt: 1 * U, lipid: 0 * U, residual: 0 * U,
    lumen: 0 * U, cyt: 0 * U, phosphate: 0 * U,
}

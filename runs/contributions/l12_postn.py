"""Q15063. PMC2857065 supports periostin binding BMP1, increased
deposition on fibronectin and pro-LOX cleavage in mouse cell models.
Transfer direction only. Use existing extracellular tags. Assume one
accessible fibronectin equivalent per periostin, spatial exclusion
of competing ligands during residence and rapid pro-LOX presentation.

At fixed extracellular BMP1 and pro-LOX vary secreted periostin.
Compare active LOX, collagen processing by free BMP1 and available
matrix sites. Count decorated and recruited in fibronectin and
periostin, recruited also in BMP1. Keep one copper per mature LOX.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pcolce2 import bmp1
from runs.contributions.l09_bmp1 import precursor, oxidase, peptide
from runs.contributions.l12_avb6 import vacant
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixRecruitment(Component):
    source = __doc__
    sites: Stock = reads_amount(U)
    postn: Stock = reads_amount(U)
    decorated: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    prolox: Stock = reads_amount(U)
    lox: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    # Assume two successive 1 T encounters at unit inputs and 2 T
    # residence. Double the l09_bmp1 effective cleavage coefficient
    # for proximity. Cross-link measurements do not fix this ratio.
    limit = parameter(2 / T, nonnegative=True)
    access = share(decorated, capacity=limit * decorated, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(2 / (U * T), nonnegative=True)
    deposit = cycle(rate=bind * sites * postn,
                    per_cycle=[move(1, sites, decorated), spend(1, postn)])
    detach = cycle(rate=off * decorated,
                   per_cycle=[move(1, decorated, sites), form(1, postn)])
    recruit = cycle(rate=bind * decorated * protease,
                    per_cycle=[move(1, decorated, recruited), spend(1, protease)])
    release = cycle(rate=off * recruited,
                    per_cycle=[move(1, recruited, decorated), form(1, protease)])
    activate = cycle(rate=cleavage * recruited * prolox,
                     per_cycle=[move(1, prolox, lox), form(1, peptide)], publish_extent=True)


postn = cell.stock(cytosol, "extracellular_periostin", U)
decorated = cell.stock(cytosol, "matrix_fn_postn", U)
recruited = cell.stock(cytosol, "matrix_fn_postn_bmp1", U)
parts: tuple[Component, ...] = (
    MatrixRecruitment(sites=vacant, postn=postn, decorated=decorated, protease=bmp1,
                      recruited=recruited, prolox=precursor, lox=oxidase, peptide=peptide),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (postn, decorated, recruited)}

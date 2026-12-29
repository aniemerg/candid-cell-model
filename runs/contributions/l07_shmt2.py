"""Connect cytosolic serine exchange to the matrix one-carbon pool.

PMID 30442778 supports SFXN1-dependent mitochondrial serine import.
P34897 RHEA:15481, PMID 25619277 support reversible SHMT2 chemistry
and the PLP-dependent tetramer. Count mature matrix holotetramers
once, folding active sites into capacity. No cytosolic SHMT2 assumed.

Compare equal ASCT1 serine pulses with and without SFXN1 delivery.
Follow cytosolic SHMT1 competition, matrix glycine and MTHFD2L formyl
output. One net cleavage yields one glycine and loads one THF. Include
the competing DMGDH input and MTO1 conversion to DHF in the matrix
folate balance. Water and protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l02_mthfd2l import methylene
from runs.contributions.l03_aadat import glycine
from runs.contributions.l06_asct1 import serine as cytosolic
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_dmgdh import thf
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixSerineEntry(Component):
    source = (
        "PMID 30442778. Assume rapid outer membrane access and a short "
        "inward pulse. Illustrative 1/T maximum, half saturation at 1 U. "
        "Ion coupling unresolved. No opposing carrier flux during delivery."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    enter = flow(
        source=outside, target=inside, rate=capacity * carrier * outside / (outside + 1 * U),
        publish_total=True,
    )


class MatrixSHMT(Component):
    source = (
        "P34897, PMID 25619277 human enzyme. Forward apparent Km 278 µM "
        "L-serine and 23 µM THF become 0.278 and 0.023 U at assumed "
        "1 mM per matrix U, borrowing ASCT1 scaling. Use a reversible "
        "two-substrate saturation approximation. Reverse half-scales "
        "of 1 U and equal 1/T maximal activities are illustrative. "
        "No measured equilibrium constant or cellular flux inferred."
    )
    enzyme: Stock = reads_amount(U)
    ser: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ks = parameter(0.278 * U, within=(0.001, 1000))
    kt = parameter(0.023 * U, within=(0.001, 1000))
    capacity = parameter(1 / T, nonnegative=True)
    _s = ser / ks
    _t = empty / kt
    _g = gly / (1 * U)
    _m = loaded / (1 * U)
    _scale = capacity * enzyme / (1 + _s + _t + _s * _t + _g + _m + _g * _m)
    forward = cycle(
        rate=_scale * _s * _t,
        per_cycle=[move(1, ser, gly), move(1, empty, loaded)], publish_extent=True,
    )
    reverse = cycle(
        rate=_scale * _g * _m,
        per_cycle=[move(1, gly, ser), move(1, loaded, empty)], publish_extent=True,
    )


sfxn1 = cell.stock(matrix, "inner_membrane_sfxn1", U)
shmt2 = cell.stock(matrix, "plp_shmt2_tetramer", U)
serine = cell.stock(matrix, "serine", U)
start: dict[Stock, Quantity] = {sfxn1: 1 * U, shmt2: 1 * U, serine: 0 * U}
entry = MatrixSerineEntry(carrier=sfxn1, outside=cytosolic, inside=serine)
reaction = MatrixSHMT(enzyme=shmt2, ser=serine, empty=thf, gly=glycine, loaded=methylene)
parts: tuple[Component, ...] = (
    entry, reaction, RemodelerAccess(pool=thf).named("matrix_thf_access"),
    *(process for stock in (sfxn1, shmt2) for process in (
        pt.synthesis(stock, 0.1 * U / T, source="Assume import and maturation offset basal loss."),
        pt.degradation(stock, 0.1 / T, source="Borrow matrix MTHFD2L effective lifetime of 10 T."),
    )),
)

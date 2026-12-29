"""Q5T7B8 with PMID 21620453 and PMID 30375385. Give the KIF24
depolymerase an abundance in its compartment and a substrate, so MPP9
capture and distal shortening draw on the same centriolar motor.

PMID 30375385 (hTERT RPE-1 and U2OS, 3D-SIM) places KIF24 with MPP9,
CEP97 and CP110 at the mother centriole distal end and reports that
KIF24 brings MPP9 there, where MPP9 binds CEP97 and so holds CP110:CEP97
on the mother. That placement is already modelled in l12_kif24_mpp9, and
each encounter there holds one motor. PMID 21620453 (Cell 145:914, human
cells) adds the other arm of the same association: KIF24 localizes
preferentially to mother centrioles, binds and depolymerizes
microtubules in vitro, remodels centriolar but not cytoplasmic
microtubules when expressed, and on loss in cycling cells permits
aberrant cilium assembly without the abnormally long centrioles seen
after CP110 or CEP97 loss.

The existing l01_kif24 shortening reaction had neither: centriolar_kif24
received only an optional zero-rate supply and
distal_centriolar_extension_dimers had no inflow at all, so both stayed
at zero and neither shortening nor MPP9 capture could run. Supply
cytoplasmic KIF24, load it at membrane-docked mothers, and grow the
exposed distal extension out of the free tubulin dimers that l06_ift74
trains and the other polymer routes already share. The consequence of
the KIF24:MPP9 association then reaches two downstream routes at once:
MPP9 capture competes with distal shortening for one centriolar motor
pool under the existing l01_kif24 allocation, and the cap that MPP9
anchors suppresses the new tubulin draw. Implemented here, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount,
)
from runs.contributions.l01_kif24 import basal, extension
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cep83 import docked
from runs.contributions.l12_cp110 import capped, phospho
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CentriolarLoading(Component):
    source = (
        "PMID 21620453 reports preferential KIF24 localization to mother "
        "centrioles; the exchange is not measured. Assumed: one effective "
        "loading encounter per docked mother, with no site limit beyond the "
        "mother count, and no preference between resting and NEK2-marked "
        "motor, so only the unmarked pool is loaded here and l01_kif24 "
        "still owns the marking step. Borrowed: 1 T capture at unit "
        "partners and 4 T residence, the distal-end association and escape "
        "scales already used for MARK4:ODF2 in l12_cp110 and the CP110:CEP97 "
        "pair in l12_cep97. Reading appendage_docked_membrane as the mother "
        "count follows l12_cp110 and restricts loading to the pre-ciliation "
        "docked cohort, which understates cycling cells; replaceable."
    )
    free: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    load = cycle(rate=capture * ends * free,
                 per_cycle=[move(1, free, motor)], publish_extent=True)
    unload = cycle(rate=escape * motor, per_cycle=[move(1, motor, free)])


class DistalExtension(Component):
    source = (
        "Substrate for the l01_kif24 depolymerase: microtubule dimers "
        "exposed at the distal end of the mother centriole. Measured "
        "context: plus-end tubulin association is about 9 /(uM s) for "
        "bovine brain tubulin in vitro at 37 C (Walker et al. 1988, J Cell "
        "Biol 107:1437, video microscopy of individual microtubules), with "
        "roughly 1625 dimers per um of a 13-protofilament lattice. Neither "
        "the local free dimer concentration at the centriole nor the number "
        "of growing ends per mother is known, so that constant cannot be "
        "carried over directly. Assumed: 0.5/(U T) elongation, matched to "
        "the competing nonciliary polymer capture in l06_ift74 so neither "
        "draw dominates by construction. It absorbs the number of open "
        "protofilament ends per mother, GTP cap dynamics, catastrophe and "
        "rescue, and the local gradient. Nucleotides follow l01_tbcd: one "
        "free dimer carries alpha GTP and beta GTP after exchange, beta GTP "
        "is hydrolyzed on incorporation and the phosphate is released, and "
        "the lattice dimer that l01_kif24 later removes returns to the "
        "resting beta GDP pool. Suppression by the cap is measured only as "
        "a phenotype: PMID 21620453 reports abnormally long centrioles with "
        "distal extensions after CP110 or CEP97 loss, and PMID 30375385 "
        "reports that MPP9 loss removes CP110:CEP97 from the mother distal "
        "end. Assumed: a half effect at 1 U capped mothers, counting the "
        "capped and bisphospho cap states of l12_cp110, which still hold "
        "both partners; the ubiquitinated and proteasome-bound "
        "intermediates are left out as committed to clearance. Spontaneous "
        "shrinkage is omitted, so the KIF24-free limit is an upper bound "
        "on extension rather than a prediction."
    )
    ends: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    extension: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    elongation = parameter(0.5 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    grow = cycle(
        rate=elongation * ends * dimers * half / (half + cap + primed),
        per_cycle=[move(1, dimers, extension), form(1, pi)],
        publish_extent=True,
    )


# One cytoplasmic pool feeding the existing centriolar_kif24 stock.
# Assumed unit-scale effective abundance: no measured KIF24 copy number
# or centriolar occupancy is available, and the other low-abundance
# centriolar proteins in this cell (TTBK2, MARK4) are held at 1 U by the
# same balance. Start at that balance rather than at zero, which would
# assert absence.
free_motor = cell.stock(cytosol, "cytoplasmic_kif24", U)
parts: tuple[Component, ...] = (
    CentriolarLoading(free=free_motor, ends=docked, motor=basal).named("l01b_kif24_loading"),
    DistalExtension(ends=docked, cap=capped, primed=phospho, dimers=soluble,
                    extension=extension, pi=phosphate_c).named("l01b_distal_mt_extension"),
    Access(pool=free_motor).named("l01b_cytoplasmic_kif24_access"),
    synthesis(free_motor, 0.05 * U / T,
              source="Assume effective supply holding 1 U free KIF24; lumps "
                     "transcription, translation and arrival. No measured rate."),
    degradation(free_motor, 0.05 / T,
                source="Borrow the 20 T KIF2A lifetime that l01_kif24 already "
                       "applies to the centriolar pool."),
)
# Compare distal extension and free tubulin draw at matched docked
# mothers while varying mobile MPP9, which both occupies the motor in
# l12_kif24_mpp9 and raises the cap that suppresses growth here. The
# released dimers return through l01_kif24 to the l01_tbcd resting pool,
# so tubulin is conserved across the loop.
start: dict[Stock, Quantity] = {free_motor: 1 * U}

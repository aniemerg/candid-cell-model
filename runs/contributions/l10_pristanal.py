"""C20 thioester → formyl-CoA + C19 aldehyde → C19 free acid.

Use only with a PHYH pulse selected to yield (2S)-pristanal. Compare
rapid ER access with retained aldehyde at identical input. Each oxidation
takes one cytosolic NAD away from C16/C17 oxidation, yielding one NADH.
Acid is held pending reactivation, never credited as pristanoyl-CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l06_phyh import product
from runs.contributions.l11_hacl2 import dehydrogenase, odd, aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PristanalBranch(Component):
    source = (
        "Human-GEM MAR00067 ALDH3A2. PMID 11341778 also finds peroxisomal "
        "oxidation, so transfer to the ER surface is optional, 1/T assumed. "
        "PMID 17956236 HACL1 retains TPP. Borrow HACL2 unit-input rates "
        "and 1 U aldehyde midpoints. C16/C17 affect this rate, reciprocal "
        "inhibition omitted. Buffer water and protons. Supply HACL1 only "
        "for an S-yielding pulse since the PHYH pool lacks stereochemistry."
    )
    lyase: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    c16: Stock = reads_amount(U)
    c17: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # ALDH3A2 P51648, human apparent Km 180 uM for NAD, PMID 18035827.
    # Assume 1000 micromolar per U for nad_plus. Retain the original low-substrate slope.
    apparent_aldh3a2_ox = parameter(0.18 * U, within=(1e-8, 100000))
    split = cycle(rate=cleavage * lyase * hydroxy,
                  per_cycle=[move(1, hydroxy, one), form(1, inside)], publish_extent=True)
    exit_to_er = cycle(rate=transfer * inside, per_cycle=[move(1, inside, outside)])
    oxidize = cycle(rate=(activity * oxidase * ox * outside / (1 * U + outside + c16 + c17))
                 * apparent_aldh3a2_ox / (apparent_aldh3a2_ox + ox),
                    per_cycle=[move(1, outside, acid), move(1, ox, red)], publish_extent=True)


hacl1, formyl, internal = (cell.stock(peroxisome, name, U) for name in (
    "hacl1_tpp", "formyl_coa", "pristanal_2s",
))
pristanal = cell.stock(cytosol, "pristanal_2s", U)
pristanate = cell.stock(cytosol, "pristanate_2s", U)
route = PristanalBranch(lyase=hacl1, oxidase=dehydrogenase, hydroxy=product, one=formyl,
                        inside=internal, outside=pristanal, acid=pristanate,
                        c16=aldehyde, c17=odd, ox=nad, red=nadh)
parts: tuple[Component, ...] = (
    route,
    synthesis(hacl1, 0 * U / T, source="Optional mature HACL1 delivery including import."),
    degradation(hacl1, 0.05 / T, source="Assume PHYH-like mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (hacl1, formyl, internal, pristanal, pristanate)}

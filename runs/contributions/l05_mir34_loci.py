"""R-HSA-4395236. PMIDs 17540599, 17554337 and 17823410
motivate p53-responsive MIR34A and shared MIR34B/C primary RNA.
Borrow SFN occupancy, limiting sites to conditional background
pulses near 0.001 U. Follow SFN competition for competent p53.
Use MIR9-3 microprocessor and Dicer scales. Assume paired cropping
of B and C in one effective encounter, rapid export and one loadable
guide per hairpin. Count two guides for each fully processed B/C
transcript, with two separate Dicer cycles. Omit loops and passengers.
The family pool in l04_mir34 represents A only in this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_dicer as d, l07_jup as sf, l04_mnt as m, transcription as tx
from runs.contributions.l04_lin28b import processor
from runs.contributions.l04_mir34 import guide
from runs.contributions.l06_mir34bc import guides
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Crop(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    primary_a: Stock = reads_amount(U)
    primary_bc: Stock = reads_amount(U)
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    c: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    single = cycle(rate=activity * enzyme * primary_a,
                   per_cycle=[spend(1, primary_a), form(1, a)])
    paired = cycle(rate=activity * enzyme * primary_bc,
                   per_cycle=[spend(1, primary_bc), form(1, b), form(1, c)])


class GuideRelease(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    bind = cycle(rate=d.processing.association * substrate * enzyme,
                 per_cycle=[spend(1, substrate), spend(1, enzyme), form(1, held)])
    release = cycle(rate=d.processing.cleavage * held,
                    per_cycle=[spend(1, held), form(1, enzyme), form(1, product)], publish_extent=True)


loci = {
    k: tuple(cell.stock(nucleus, "mir34" + k + "_" + suffix, U)
             for suffix in ("promoter", "p53", "primary"))
    for k in ("a", "bc")
}
hairpin = tuple(cell.stock(cytosol, "pre_mir34" + k, U) for k in "abc")
bound = tuple(cell.stock(cytosol, "dicer1_mir34" + k, U) for k in "abc")
parts: tuple[Component, ...] = (
    *(part for k, (vacant, occupied, primary) in loci.items() for part in (
        sf.SFNBinding(free=sf.p53, vacant=vacant, bound=occupied, opened=ac.opened,
                      closed=ac.closed).named("p53_mir34" + k),
        m.MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=occupied, message=primary).named("transcribe_mir34" + k),
    )),
    Crop(enzyme=processor, primary_a=loci["a"][2], primary_bc=loci["bc"][2],
         a=hairpin[0], b=hairpin[1], c=hairpin[2]),
    *(GuideRelease(enzyme=d.active, substrate=pre, held=complexed, product=out).named("dice_mir34" + k)
      for k, pre, complexed, out in zip("abc", hairpin, bound, (guide, *guides))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*loci["a"], *loci["bc"], *hairpin, *bound)}

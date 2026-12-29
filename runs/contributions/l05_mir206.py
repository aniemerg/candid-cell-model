"""R-HSA-1912366. Human NOTCH3 reporter PMID 19723635 and human
myoblast work PMID 26272918 motivate a conditional MyoD-responsive
miR-206 cohort. Combine promoter and target evidence as a hypothesis.
Supply available NOTCH3 message, without the epithelial expression
pulse or thymocyte miR-150. Provide one competent MyoD dimer per
occupied footprint and a small optional Pol II weight. Borrow SFN
binding, MIR34 cropping and miR-132 capture scales. Dicer and AGO2
are shared. Follow reduced free template into translation without
altering chains already committed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l05_mir34_loci as mir, l05_notch3 as notch, l06_mir132 as risc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Crop206(Component):
    source = "One exported hairpin per primary transcript, 1/T at unit processor."
    enzyme: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    hairpin: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    crop = cycle(rate=rate * enzyme * primary,
                 per_cycle=[spend(1, primary), form(1, hairpin)])


myod, vacant, occupied, primary = (
    cell.stock(nucleus, k, U) for k in ("competent_myod_dimer", "mir206_promoter", "myod_mir206", "pri_mir206")
)
hairpin, held, guide, loaded, bound = (
    cell.stock(cytosol, k, U) for k in (
        "pre_mir206", "dicer1_mir206", "mir206", "ago2_mir206", "notch3_mir206_ago2_tnrc6c",
    )
)
parts: tuple[Component, ...] = (
    mir.sf.SFNBinding(free=myod, vacant=vacant, bound=occupied,
                      opened=ac.opened, closed=ac.closed).named("myod_mir206_binding"),
    mir.m.MNTTemplate(productive=ac.productive, actb=mir.tx.actb_available, aldh2=mir.tx.aldh2_available,
                      available=occupied, message=primary).named("transcribe_mir206"),
    Crop206(enzyme=mir.processor, primary=primary, hairpin=hairpin),
    mir.GuideRelease(enzyme=mir.d.active, substrate=hairpin, held=held, product=guide).named("dice_mir206"),
    Access(pool=loaded).named("mir206_loaded_access"),
    # The miR-206 promoter here, the CDK4 hold of l12b_cdk4_myod1 and the
    # TGFBR3 E-box of l04_tgfbr3_myod all draw the competent dimer, so
    # its one policy sits here with its declaration.
    Access(pool=myod).named("competent_myod_dimer_access"),
    risc.Mecp2Target(guide=guide, ago2=risc.ago.ago2, loaded=loaded, effector=risc.effector,
                     message=notch.message, bound=bound).named("notch3_mir206_capture"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (myod, vacant, occupied, primary, hairpin, held, guide, loaded, bound)
}

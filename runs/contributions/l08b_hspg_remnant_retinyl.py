"""R-HSA-2423785. The retinyl-ester remnant docks on apoE and HSPG first.

The record binds a chylomicron remnant carrying all-trans retinyl esters
to apoE and a heparan sulfate proteoglycan, the surface step that comes
before receptor uptake. The cell has that capture for the generic
particle: l08_lipc docks hepatic lipase on the syndecan-1 heparan
sulfate of l02_sdc1 and catches the apoB48 remnant pool of l06_apobr on
it, naming the product for apoE, then hands it to LDLR. What it does not
catch is the retinyl-ester-bearing particle, which l11_cm_retinyl exports
as its own tracer and which l08b_ldlr_remnant_retinyl takes straight into
an endosome on LDLR. So the ester particle reached a receptor without
ever passing the surface proteoglycan that the record puts first.

What this adds, and what it deliberately does not. Capture of the
exported ester particle on the proteoglycan-held lipase, and its release
again. Not a second route into the cell: l08b_ldlr_remnant_retinyl
already takes that particle from the free pool to the endosome on
surface LDLR, and adding a handoff from the held complex to the same
endosome would count the receptor path twice. The record is a binding
step, so binding is what is built, and its effect is sequestration.

Which free partner becomes limiting, and what sees it. The
proteoglycan-held lipase. One docked unit holds one particle, so the
ester particle and the generic apoB48 remnant of l08_lipc compete for
the same docked pool, and every capture withdraws a unit that l08_lipc
would otherwise use for its own catch or hand to LDLR. That pool was
already drawn by three cycles there with no allocation policy, so one is
added at its declaration. On the other side the exported ester pool is
now drawn twice, by this capture and by the LDLR uptake in
l08b_ldlr_remnant_retinyl, so it needs its first policy as well, added
at its declaration in l11_cm_retinyl. The downstream reaction that sees
the change is that LDLR uptake: holding ester particles on the surface
lowers the free pool it draws, so endosomal ester, the retinol released
from it and the palmitate that follows all fall, and with them the
retinyl ester store of l11_rbp1 that the recovered retinol rebuilds.
Raising syndecan-1 or hepatic lipase therefore slows retinoid recovery
in this form rather than speeding it, which is the opposite of what a
handoff would do and is worth testing as such.

Evidence by kind. Measured, or asserted by the record's references
(PMID 18507396, PMID 15583000): that the ester-bearing remnant is held
at the surface through apoE and heparan sulfate proteoglycan. Borrowed:
both rates, from the l08_lipc bridge, which took its 4/(U T) capture and
1/T escape as assumptions for the generic remnant on the same docked
lipase, so the ester particle is held on the same terms. PMID 8175774,
cited there, is the measurement behind proteoglycan-held lipase raising
remnant binding about threefold, and PMID 9395455 that catalysis is not
needed for it. Assumed: that the ester-bearing particle binds like the
generic one, that one particle occupies one docked unit, and that apoE
on the particle is inside the particle unit, as l08b_ldlr_remnant_retinyl
also assumes, since the cell has no free apoE pool. Unknown, not zero:
l08_hdl_apoc states that apoE exists here only on remnant particles, so
no apoE occupancy is counted on either side of this binding.

Not included. Hepatic lipase acting on the held particle, any
compositional change while it is held, and the apoE-independent capture
routes. The held complex can only go back to the free pool.

Compare the exported ester pool, endosomal ester, cytosolic retinol and
the retinyl ester store at matched LDLR as docked lipase varies,
including zero, and against the generic apoB48 remnant loaded to show
the competition for one docked unit. Count the particle across free,
held and endosomal states. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_lipc import docked
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cm_retinyl import exported
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProteoglycanCapture(Component):
    source = (
        "R-HSA-2423785 with PMID 18507396 and PMID 15583000 for the "
        "apoE and heparan sulfate hold. Borrow the 4/(U T) capture and "
        "1/T escape that l08_lipc assumes for the generic remnant on the "
        "same proteoglycan-held lipase, and assume the ester-bearing "
        "particle binds like it, one particle per docked unit. The "
        "docked lipase is spent while occupied and returned on release, "
        "as in that file, so it is the partner that runs out. No "
        "handoff to a receptor is added here."
    )
    remnant: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(4 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    catch = cycle(rate=capture * remnant * docked,
                  per_cycle=[spend(1, remnant), spend(1, docked), form(1, held)],
                  publish_extent=True)
    drop = cycle(rate=escape * held,
                 per_cycle=[spend(1, held), form(1, remnant), form(1, docked)],
                 publish_extent=True)


# One new stock, the held complex of the record, labelled under the
# cytosol handle as the other surface complexes in these files are. It
# starts empty and is drawn only by the release above.
held = cell.stock(cytosol, "sdc1_hs_lipc_apoe_retinyl_remnant", U)
parts: tuple[Component, ...] = (
    ProteoglycanCapture(remnant=exported, docked=docked,
                        held=held).named("l08b_hspg_retinyl_remnant_capture"),
    # Release above and the LRP uptake in l08b_lrp_remnant_uptake both
    # draw the held complex, so it carries one policy here.
    Access(pool=held).named("l08b_hspg_retinyl_remnant_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

"""R-HSA-2429643. The held ester can be cut at the surface, not only inside.

Reactome annotates the neutral retinyl ester hydrolase twice: once on the
remnant already inside an endosome, R-HSA-2404140, which
l08b_ldlr_remnant_retinyl builds, and once on the remnant still held
outside on heparan sulfate with apoE, this record. The same three
references stand behind both (PMID 2793848 Harrison and Gad 1989,
PMID 1856611 Gad and Harrison 1991, PMID 9925661 Hagen et al. 1999), and
they are why: neutral and acid activity was found in plasma-membrane as
well as microsomal and endosomal preparations from rodent liver, so the
ester can be cut before the particle is taken in. Both are rodent, so
both steps are borrowed for a human cell, and no enzyme is named in
either: Reactome states that no neutral retinyl ester hydrolase has been
characterised and that the route of retinol to the cytosol is unknown.
This step therefore carries no enzyme stock and no active abundance
either, for the same reason and with the same 1/T effective scale, so
the two cuts stay comparable.

What limits it. The held complex, which l08b_hspg_remnant_retinyl makes
by catching the exported ester particle on the proteoglycan-docked
lipase of l08_lipc. That complex is the only substrate and it is drawn
three ways now: release back to the free pool, uptake on LRP in
l08b_lrp_remnant_uptake, and this cut, all under the one policy its
declaring file carries. So the docked lipase supply sets how much
substrate exists at all, and the LRP route competes for it directly:
with plenty of surface LRP1 the particle goes in whole and is cut in the
endosome, and with little, more of it is cut where it hangs. Those are
two routes to the same retinol and the comparison between them is the
point of having both.

How it affects the next use of the product. The retinol goes to the same
cytosolic pool as the endosomal cut, the l11_rbp1 all-trans retinol that
apo-RBP1 binds and LRAT re-esterifies into the single ester store, which
l11_cm_retinyl exports again and RPE65 draws, so either route rebuilds
the store. The acyl chain differs: cut at the surface it is released
outside, into the exchangeable palmitate bath of l08_fabp1, where the
FABP1 passage and the FATP routes of l10_fatp1 and l08_fatp4 take it up,
rather than appearing inside the endosome as it does on the other route.
Taking it as palmitate is the same assumption the endosomal cut makes,
palmitate being the usual chylomicron retinyl ester acyl group. The
emptied particle joins the same ledger entry that route declares, and
the docked lipase returns to l08_lipc, which assumes, as the LRP route
does, that it is not carried off with the particle.

Measured, borrowed, assumed. Measured: that neutral and acid retinyl
ester hydrolase activity is present at the plasma membrane as well as in
endosomes, in rodent liver. Borrowed: the 1/T effective rate from the
endosomal cut in l08b_ldlr_remnant_retinyl, which took it as the
unit-input scale of these files. Assumed: that the held complex is as
good a substrate as the internalised one, that one ester gives one
retinol, one palmitate and one emptied particle, and that the retinol
reaches the cytosol in the same step, which lumps a translocation
Reactome calls unknown. Replace all of it when an enzyme is named.

Compare cytosolic retinol, the retinyl ester store, the outside palmitate
bath and the endosomal ester at matched docked lipase as surface LRP1
varies, including zero, which should move the cut from the endosome to
the surface. Count the retinoid across the exported, held, endosomal and
cytosolic pools and the store. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_fabp1 import bath as outside_palmitate
from runs.contributions.l08_lipc import docked
from runs.contributions.l08b_hspg_remnant_retinyl import held
from runs.contributions.l08b_ldlr_remnant_retinyl import emptied
from runs.contributions.l11_rbp1 import retinol


class SurfaceEsterHydrolysis(Component):
    source = (
        "R-HSA-2429643. No neutral retinyl ester hydrolase has been "
        "identified (PMID 2793848, PMID 1856611, PMID 9925661, all "
        "rodent) and the route of retinol to the cytosol is unknown, so "
        "this is an effective cut with no enzyme stock, at the 1/T scale "
        "the endosomal cut in l08b_ldlr_remnant_retinyl uses. One ester "
        "gives one retinol in the cytosol, one palmitate outside and one "
        "emptied particle, and the docked lipase is returned. Water and "
        "protons buffered."
    )
    complex_: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    emptied: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    cleavage = parameter(1 / T, nonnegative=True)
    cut = cycle(
        rate=cleavage * complex_,
        per_cycle=[spend(1, complex_), form(1, alcohol), form(1, acyl), form(1, emptied),
                   form(1, platform)],
        publish_extent=True,
    )


# No new stock: the held complex, both products, the emptied ledger and
# the docked lipase are declared elsewhere, so nothing starts here.
parts: tuple[Component, ...] = (
    SurfaceEsterHydrolysis(complex_=held, alcohol=retinol, acyl=outside_palmitate,
                           emptied=emptied, platform=docked).named("l08b_surface_nreh_cut"),
)
start: dict[Stock, Quantity] = {}

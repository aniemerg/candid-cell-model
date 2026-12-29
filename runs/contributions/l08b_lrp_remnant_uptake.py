"""R-HSA-2404131. The LRP route takes the held remnant in.

The record internalises the proteoglycan-held, apoE-bearing remnant
carrying all-trans retinyl esters, with the LRP family as the catalyst
group. This is the step after the binding that l08b_hspg_remnant_retinyl
builds, and it is the reason that file left its held complex with no exit
but release: the receptor route for the held form is this record, not the
direct LDLR uptake, which l08b_ldlr_remnant_retinyl already takes from
the free pool.

Which receptor. Reactome names LRP10 in the catalyst group. The cell has
no LRP10 cohort and one shared surface LRP1, declared in l11_a1m and
reused for decorin clearance in l02_dcn_clearance and for the GPC3-IHH
complex in l02_ihh_gpc3. That pool is read here rather than a second LRP
declared, which is an explicit substitution: LRP1 is the long-standing
remnant receptor and the record's own reference (PMID 7683668) is about
LRP-mediated remnant uptake, but it is not the paralogue Reactome lists,
and the hepatocyte LRP10 abundance in the packet, 3.89e3 copies per cell,
is not converted to U and sets nothing here.

Receptor bookkeeping, and what is conserved. The receptor is read, not
spent, the same choice l08b_ldlr_remnant_retinyl makes for LDLR: l11_a1m
owns the LRP1 cohort and the other users read it, and no internalisation
and return cycle for it is resolved here, so counting it into a complex
would move the same receptor twice. The proteoglycan-docked lipase is
different: one docked unit went into the held complex when the particle
was caught, and the particle is what leaves, so the docked unit is
returned to the l08_lipc pool on internalisation. That keeps its balance
whole and is an assumption, not a measurement: whether the lipase is
co-internalised is not resolved, and if it is, this returns one unit too
many.

Where the cargo goes, and what uses it. Into the early-endosome CR:atREs
pool of l08b_ldlr_remnant_retinyl, the same destination its LDLR route
fills, so the two paths converge rather than each building an endosome of
its own. There the effective hydrolysis in that file cuts the ester to
cytosolic all-trans retinol and an endosomal fatty acid, the retinol
going to the l11_rbp1 pool where apo-RBP1 binds it and LRAT rebuilds the
ester store, and the acid reaching the cytosolic palmitate of
l05_pnpla2. Nothing new is needed downstream.

Which source and destination move against each other. The held complex
falls and the endosomal pool rises, one for one, and the docked lipase
returns to the surface as it does. Because the held complex is now drawn
by both release and this uptake, it gets its one allocation policy, in
the file that declares it. Upstream the competition is sharper than it
looks: the proteoglycan capture withdraws particles from the free pool
that the LDLR route draws, and this step returns them to the cell by a
different receptor, so raising syndecan-1 or hepatic lipase now shifts
the balance between the two routes instead of simply slowing recovery,
which is what l08b_hspg_remnant_retinyl said should be tested.

Evidence by kind. Measured, or asserted by the record's reference:
LRP-mediated uptake of the apoE-bearing remnant held on heparan sulfate.
Borrowed: the rate. The 1/(U T) handoff is the one l08_lipc assumes for
passing its held generic remnant to LDLR, chosen there so half the held
particles reach a receptor at 1 U, and it is reused unchanged so the two
handoffs sit on one scale. Assumed: that the ester-bearing particle is
handed over like the generic one, that one receptor serves one particle,
and that LRP1 stands for the family. Unknown, not zero: no rate,
affinity or paralogue preference is taken from the reference, and the
apoE on the particle is inside the particle unit, since the cell has no
free apoE pool, as l08_hdl_apoc states.

Compare the held complex, the free exported ester, the endosomal pool,
cytosolic retinol and the retinyl ester store at matched docked lipase as
surface LRP1 varies, including zero, and against the LDLR route alone.
Count the particle across free, held and endosomal states and the docked
lipase across free, docked and held. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_lipc import docked
from runs.contributions.l08b_hspg_remnant_retinyl import held
from runs.contributions.l08b_ldlr_remnant_retinyl import endosome
from runs.contributions.l11_a1m import receptor


class ReceptorHandoff(Component):
    source = (
        "R-HSA-2404131 with PMID 7683668 for LRP-mediated uptake of the "
        "held apoE remnant. Borrow the 1/(U T) handoff l08_lipc assumes "
        "for passing its held remnant to a receptor. The receptor is "
        "read and retained, as for LDLR in l08b_ldlr_remnant_retinyl; "
        "the docked lipase that the complex held is returned, which "
        "assumes it is not co-internalised. One particle per receptor."
    )
    complex_: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    handoff = parameter(1 / (U * T), nonnegative=True)
    internalize = cycle(
        rate=handoff * complex_ * receptor,
        per_cycle=[spend(1, complex_), form(1, endosome), form(1, platform)],
        publish_extent=True,
    )


# No new stock: the held complex, the endosomal pool, the docked lipase
# and the receptor are all declared elsewhere, so nothing starts here.
parts: tuple[Component, ...] = (
    ReceptorHandoff(complex_=held, receptor=receptor, endosome=endosome,
                    platform=docked).named("l08b_lrp_retinyl_remnant_uptake"),
)
start: dict[Stock, Quantity] = {}

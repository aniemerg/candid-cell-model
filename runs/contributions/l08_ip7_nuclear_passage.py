"""1-IP7 crosses the assembled nuclear pore, joining the two inositol
pyrophosphate cycles the cell kept apart (R-HSA-1855212, Reactome human
release 99, "1/3-PP-IP5 transports from the cytosol to the nucleus").

Both ends already existed and nothing connected them. l10_cyto_ip8
declares the cytosolic 1-IP7 pool and runs PPIP5K1 and IP6K1 through it
to cytosolic IP8, with IP6K3 finishing the conversion; l10_nuclear_ip8
declares a nuclear 1-IP7 pool and partitions PPIP5K2 and IP6K2 into the
nucleus to make nuclear IP8 from it. Each side had its own producers and
consumers and the metabolite could not move between them, so the two
cycles were effectively two separate metabolites with one name.

Which source and destination move oppositely, and what uses the cargo
on each side. One molecule leaves whichever compartment is the fuller
and arrives in the other, so the two pools move in opposite directions
by construction and the net direction is set only by the standing
amounts. What uses it on arrival in the nucleus: the nuclear PPIP5K2
and IP6K2 cohorts of l10_nuclear_ip8, which carry it on to nuclear IP8
at one ATP each. What it is taken from in the cytosol: the same
conversion to cytosolic IP8 and the NUDT4 route, so the crossing
partitions one metabolite between two kinase sets rather than adding
any. The carrier is the pore itself, read and retained.

The catalyst group is the pore, and that is the conditional. Reactome
lists AAAS, NDC1, NUP107, NUP133, NUP155 and NUP160 as the catalyst for
this step -- structural nucleoporins, not a transporter, because the
step is diffusion through an assembled channel. This cell builds that
channel: l08_nup93 completes the inner scaffold onto the
POM121/NUP107-160/AHCTF1 seed using NDC1, and l08_nup62 holds the
completed scaffold and the central channel made from it. The rate here
is first order in the completed scaffold, so with no pore assembled
there is no crossing however much 1-IP7 there is, and postmitotic pore
assembly gates the exchange. That is the honest form of a "catalyst
group" made of scaffold proteins.

Measured, borrowed and assumed. Measured: that the species crosses, and
that the pore is what it crosses. No permeability, rate or selectivity
is reported for an inositol pyrophosphate at the pore, so the
coefficient is assumed: 0.5/(U T) per completed scaffold U, which at
unit pore gives a 2 T equilibration, fast next to the 1/T kinase steps
on either side but not instantaneous, so the two pools stay distinguishable
over a short pulse. One coefficient serves both directions, which makes
equal amounts give no net flux -- the correct behaviour for diffusion
through a channel and the reason no driving force is asserted. What it
absorbs: the number of pores per scaffold equivalent, the real channel
permeability, any charge effect on a highly charged polyanion, and any
binding to nuclear proteins that would retain it on arrival.

Of record and setting nothing: the hepatocyte copies per cell for the
listed nucleoporins -- AAAS 1.42e5, NUP107 9.19e4, NUP133 8.69e4,
NUP160 7.04e4 (PMID 35579278, EV2 Tab3, rows 9385, 4787, 7656, 5310) --
and their half-lives, NUP107 179.635 and 253.133 h, NUP133 164.064 and
151.894 h, NUP155 205.378 and 220.504 h (PMID 29449567, Data 2, rows
3148, 3149, 3151). These are whole-cell gene-level counts and lifetimes
for subunits, not assembled pores, and l08_nup93 already counts 32
anchored modules and 16 NUP188 per completed scaffold on its own
stoichiometry. No amount or lifetime is taken from them here, and no
turnover is added: l08_nup62 and l08_nup93 own the pore.

This module declares no stock and sets no starting amount: both 1-IP7
pools and the scaffold are declared by their owners, and both IP7 pools
already carry their own allocation policies, so none is added here.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_nup62 import scaffold
from runs.contributions.l10_cyto_ip8 import ip7 as cytosolic
from runs.contributions.l10_nuclear_ip8 import ip7 as nuclear


class PorePassage(Component):
    """Diffusion of one 1-IP7 through an assembled pore, either way.

    Only net downhill transfer is requested, so neither owner's
    allocation can reverse the flux. The pore is read and retained.
    """

    source = (
        "R-HSA-1855212 gives the crossing and names structural "
        "nucleoporins as its catalyst group, which is diffusion through "
        "an assembled channel rather than carrier-mediated transport. "
        "No permeability is reported for an inositol pyrophosphate at "
        "the pore, so assume 0.5/(U T) per completed scaffold -- a 2 T "
        "equilibration at unit pore, faster than the kinase steps on "
        "either side but not instantaneous. Equal both ways, so equal "
        "amounts give no flux. Charge and nuclear retention are absorbed."
    )
    pore: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    nuc: Stock = reads_amount(U)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    _scale = permeability * pore
    inward = flow(source=cyt, target=nuc,
                  rate=_scale * downhill.of(cyt, nuc), publish_total=True)
    outward = flow(source=nuc, target=cyt,
                   rate=_scale * downhill.of(nuc, cyt), publish_total=True)


parts: tuple[Component, ...] = (
    PorePassage(pore=scaffold, cyt=cytosolic, nuc=nuclear).named("l08_ip7_pore_passage"),
)
# Illustrative: with PPIP5K1 and IP6K1 loading the cytosolic pool,
# compare nuclear and cytosolic IP8 as the completed scaffold is raised
# from zero, and with the nuclear kinase cohorts withheld. Count each
# 1-IP7 once across the two compartments and the two IP8 products.
start: dict[Stock, Quantity] = {}

"""R-HSA-9020438 RHOT2:GTP, with R-HSA-9020437 RHOT2:GDP as its spent form.

Reactome R-HSA-9013419, RHOT2 GTPase cycle: Miro2 Q8IXI1 on the outer
membrane binds GTP, and a guanine exchange step (R-HSA-9018826, with
RAP1GDS1 by homology to fly Vimar, PMID 27716788) replaces GDP.
l03_rhot2 already hydrolyses ATP and GTP on the C-terminal domain as a
catalyst and holds no nucleotide. Nothing in the cell read the loaded
state of the first GTPase domain, the one tied to effectors.

Here untagged outer membrane RHOT2 of l03_rhot2 takes one cytosolic
GTP of l10_cyclase, hydrolyses it slowly to a GDP form and sheds the
GDP, which can rebind. Only the GTP form holds mobile TRAK2 of
l09_trak2, and the held adaptor boards kinesin-1 for a run, with the
classes l12_trak2_rhot1 uses for Miro1. PMID 16630562 (Fransson et al.
2006, COS cells) shows Miro-2 binding GRIF-1 (TRAK2) and OIP106.
The GTP dependence is borrowed from Miro1, where a GTP-locked first
domain recruits more TRAK2 (MacAskill et al. 2009, Mol Cell Neurosci
40:301, rat neurons). All-or-none here is an assumption.

Another component sees less mobile TRAK2 for RHOT1 and Kir2.1
delivery and less mobile kinesin-1, in proportion to GTP-loaded
RHOT2, and a high cytosolic GDP to GTP ratio parks RHOT2 in the form
that holds no adaptor. RHOT2 with a loaded first domain is outside
the Parkin route and the C-terminal hydrolysis of l03_rhot2, which
both read the empty form; that undercounts hydrolysis on loaded
chains. RHOT2 is an optional pulse in l03_rhot2 and starts at zero,
so the default cell is unchanged. Measured hepatocyte RHOT2 is 1.77e5
copies per cell (Niu et al., PMID 35579278, row 7108), not yet mapped
to U. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l03_rhot2 import active
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_trak2 import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_trak2_rhot1 import MiroAdaptor, MitochondrialRun
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FirstDomainCycle(Component):
    source = (
        "All rates assumed on the illustrative U, T scale. One T "
        "encounter with unit GTP or GDP and 1 T residence for either "
        "nucleotide. The effective exchange absorbs the RAP1GDS1 step "
        "of R-HSA-9018826, whose amount here is unknown, not zero. "
        "Hydrolysis at 0.1/T, a tenth of release, reflects the weak "
        "intrinsic activity of the Miro first domain; PMID 30513825 "
        "measured the isolated human domains but its values are not "
        "mapped to T. Buffer water, protons and magnesium."
    )
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(0.1 / T, nonnegative=True)
    load = cycle(rate=capture * empty * gtp,
                 per_cycle=[move(1, empty, loaded), spend(1, gtp)], publish_extent=True)
    unload = cycle(rate=release * loaded, per_cycle=[move(1, loaded, empty), form(1, gtp)])
    hydrolyse = cycle(rate=hydrolysis * loaded,
                      per_cycle=[move(1, loaded, spent), form(1, pi)], publish_extent=True)
    shed = cycle(rate=release * spent, per_cycle=[move(1, spent, empty), form(1, gdp)])
    rebind = cycle(rate=capture * empty * gdp, per_cycle=[move(1, empty, spent), spend(1, gdp)])


class Miro2Adaptor(MiroAdaptor):
    source = (
        "PMID 16630562, qualitative Miro-2 binding of TRAK2. One TRAK2 "
        "per GTP-loaded RHOT2 with the l12_trak2_rhot1 values of "
        "1/(U T) encounter and 2 T residence, assumed. GTP is taken "
        "as protected while the adaptor is held."
    )


class Miro2Run(MitochondrialRun):
    source = (
        "Borrow the Miro1 run of l12_trak2_rhot1 unchanged: one "
        "kinesin-1 per held adaptor, one ATP budget unit per run and "
        "calcium arrest through the EF hands, which Miro2 shares. "
        "No Miro2-specific rate is known."
    )


charged, spent, held, loaded = (
    cell.stock(cytosol, name, U) for name in (
        "outer_membrane_rhot2_gtp", "outer_membrane_rhot2_gdp",
        "outer_membrane_rhot2_trak2", "rhot2_trak2_kinesin1",
    )
)
parts: tuple[Component, ...] = (
    FirstDomainCycle(empty=active, loaded=charged, spent=spent, gtp=gtp, gdp=gdp,
                     pi=phosphate_c).named("l03_rhot2_first_domain_cycle"),
    Miro2Adaptor(first=charged, second=free, pair=held).named("l03_rhot2_gtp_trak2_binding"),
    Miro2Run(held=held, motor=mobile, loaded=loaded, track=polymer, brake=calcium,
             atp=atp_c, adp=adp_c, pi=phosphate_c).named("l03_rhot2_trak2_kinesin_run"),
    Access(pool=charged).named("l03_rhot2_gtp_access"),
    Access(pool=held).named("l03_rhot2_trak2_access"),
    Access(pool=loaded).named("l03_rhot2_trak2_kinesin_access"),
)
# The empty form keeps its policy in l12_rhot2_prkn and its loss in
# l03_rhot2. Loaded, spent, held and running forms each count one RHOT2
# and return to the empty form before retirement. Illustrative: pulse
# 1 U RHOT2 and compare RHOT1 runs and Kir2.1 arrival across the
# cytosolic GTP to GDP ratio.
start: dict[Stock, Quantity] = {charged: 0 * U, spent: 0 * U, held: 0 * U, loaded: 0 * U}

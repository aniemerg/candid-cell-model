"""Q9HCM2 PLXNA4. A fourth A-type plexin that takes SEMA3A through
NRP1 and a membrane-bound class 6 semaphorin without a neuropilin.

UniProt Q9HCM2: coreceptor for SEMA3A, by similarity to mouse.
PMID 19909241 (Zachary 2009, review) places plexins with neuropilins
in class 3 semaphorin receptor complexes. Mouse neurons: Suto et al.,
J Neurosci 2005, report that Plexin-A4 carries SEMA3A responses with
NRP1 and binds SEMA6A directly; Yaron et al., Neuron 2005, report
Plexin-A4 as the main SEMA3A plexin of sensory and sympathetic
neurons, with Plexin-A3 for SEMA3F. Human conservation is assumed.
The cell had PLXNA1, PLXNA2 and PLXNA3 on SEMA3A and no class 6
semaphorin.

One surface PLXNA4 commits with one NRP1 and one SEMA3A, borrowing
the l05_plxna2 capture (mouse Sema3A-PlxnA2-Nrp1 structure, PMID
23104057). Or it binds one SEMA6A presented by a neighbouring cell,
reversibly and with no neuropilin. Two liganded units of one kind
pair into a dimer that resets membrane RAP1B-GTP, as in
l01_plexin_rap (PMID 22253263, purified plexin intracellular regions,
dimer-activated Rap GAP). That activity is borrowed across the
family and is not shown for PLXNA4 in the sources read here.

Recruited partners and what they withhold: SEMA3A and NRP1 taken
here are unavailable to PLXNA1 priming of CRMP2, to PLXNA2, PLXNA3
and FARP2. PLXNA4 held by SEMA6A is unavailable to SEMA3A, so a
class 6 input lowers the class 3 draw. Active RAP1B reset here is
lost to talin recruitment. Neuronal context, off without surface
PLXNA4. Compare CRMP2 priming and RAP1B-talin at matched SEMA3A with
PLXNA4 varied, with and without SEMA6A. PLXNA4 is conserved over
free + liganded singles + two per dimer, apart from supply and loss.

Absorbed or unresolved: no affinity is taken for either ligand.
Mixed dimers across contexts or with other plexins, cis SEMA6A on
the same cell, SEMA6B, and receptor internalization are not
modeled. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_sema3a import ligand as sema3a, nrp1
from runs.contributions.l05_plxna2 import PlexinRapGap, PlexinTwoAssembly, active, idle, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlexinFourAssembly(PlexinTwoAssembly):
    source = (
        "UniProt Q9HCM2 and Suto et al., J Neurosci 2005 (mouse). No "
        "affinity is taken. Borrow committed capture at 1/(U U T) from "
        "l05_plxna2, so PLXNA4 differs from the other A plexins by "
        "supply alone."
    )


class DirectSemaphorinCapture(Component):
    source = (
        "Suto et al., J Neurosci 2005 (mouse): SEMA6A binds Plexin-A4 "
        "without a neuropilin. Assume 1:1 reversible binding at "
        "1/(U T) with 2 T residence. The affinity is not taken."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * receptor * ligand,
                 per_cycle=[spend(1, receptor), spend(1, ligand), form(1, site)],
                 publish_extent=True)
    unbind = cycle(rate=release * site,
                   per_cycle=[spend(1, site), form(1, receptor), form(1, ligand)])


class PlexinFourRapGap(PlexinRapGap):
    source = (
        "PMID 22253263 dimer-activated Rap GAP, borrowed across plexin "
        "family members with the l01_plexin_rap pairing, 2 T residence "
        "and 1/T hydrolysis at unit dimer. One GDP retained and one Pi "
        "released per RAP1B."
    )


receptor = cell.stock(cytosol, "surface_plxna4", U)
# Membrane-bound ligand on a neighbouring cell, indexed to cytosol
# like the other outside pools. An input, absent at the start.
sema6a = cell.stock(cytosol, "sema6a_outside", U)
class3_site = cell.stock(cytosol, "liganded_nrp1_plxna4", U)
class3_dimer = cell.stock(cytosol, "liganded_nrp1_plxna4_dimer", U)
class6_site = cell.stock(cytosol, "sema6a_plxna4", U)
class6_dimer = cell.stock(cytosol, "sema6a_plxna4_dimer", U)
parts: tuple[Component, ...] = (
    PlexinFourAssembly(receptor=receptor, site=class3_site, dimer=class3_dimer, nrp=nrp1,
                       ligand=sema3a).named("l05_plxna4_nrp1_assembly"),
    PlexinFourRapGap(site=class3_site, enzyme=class3_dimer, loaded=active, spent=idle,
                     pi=phosphate_c).named("l05_plxna4_nrp1_rap_reset"),
    DirectSemaphorinCapture(receptor=receptor, ligand=sema6a,
                            site=class6_site).named("l05_plxna4_sema6a_capture"),
    PlexinFourRapGap(site=class6_site, enzyme=class6_dimer, loaded=active, spent=idle,
                     pi=phosphate_c).named("l05_plxna4_sema6a_rap_reset"),
    # Both ligand contexts and loss draw on free PLXNA4; unbinding and pairing on the SEMA6A unit.
    Access(pool=receptor).named("l05_surface_plxna4_access"),
    # The class 3 liganded site is claimed by homodimer pairing above
    # and now by the mixed PLXNA1:PLXNA4 unit of l02b_plxna1_plxna4
    # (PMID 25335892), so it gets the one ceiling of its owner.
    Access(pool=class3_site).named("l05_liganded_nrp1_plxna4_access"),
    Access(pool=class6_site).named("l05_sema6a_plxna4_access"),
    synthesis(receptor, 0 * U / T, source="Optional neuronal surface PLXNA4 pulse."),
    degradation(receptor, 0.05 / T, source=(
        "Assumed 20 T free surface lifetime, as for PLXNA3. Liganded "
        "units protected over the pulse."
    )),
)
start: dict[Stock, Quantity] = {
    receptor: 0 * U, sema6a: 0 * U, class3_site: 0 * U, class3_dimer: 0 * U,
    class6_site: 0 * U, class6_dimer: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_plxna4 = measured_lifetime("PLXNA4", receptor)
parts = life_plxna4.renew(parts)
start.update(life_plxna4.start)

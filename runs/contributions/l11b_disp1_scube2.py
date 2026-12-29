"""What the surface Hh-Np pool is waiting for: a FURIN-cut DISP1 and a
SCUBE2 acceptor. Release the dual-lipid ligand, hand SHH to PTCH1, and
return the carrier.

R-HSA-5362549 (Reactome human release 99, in R-HSA-5358346 Hedgehog
ligand biogenesis) traffics Hh-Np -- DHH O43323, IHH Q14623 and SHH
Q15465, each palmitoylated and cholesterol-modified -- to the plasma
membrane. That leg is already in this cell: l11_shh, l11_ihh and
l11_hhat each run their dual-lipid chain through the shared COPII
capacity of l11_copii and the SurfaceDelivery step, ending at
`shh_dual_surface`, `ihh_surface` and `dual_lipid_dhh_surface`. Repeating
it would be a second copy, and the COPII capacity that limits it already
has an allocation policy. The step this change adds is the one l02_gpc5
names as missing in its own notes: "DISP and SCUBE2 release is not
represented."

What limits the use of the delivered product. Both references of the
event are reviews -- PMID 23719536 (Briscoe and Thérond, Nat Rev Mol Cell
Biol 2013;14:416-29) and PMID 21257310 (Gallet, Trends Cell Biol
2011;21:238-46) -- and both make the same point: lipidation is what
tethers the ligand to the outer leaflet of the producing cell, so
accessory factors, not diffusion, control release and spread. PMID
34515747 (Ehring and Grobe, Biochem Soc Trans 2021;49:2455-63) states it
directly: all Hh proteins are secreted dually lipidated and firmly
tether to the outer plasma membrane leaflet of their producing cells,
where they multimerise into storage platforms that recruit release
factors, one of which is the soluble glycoprotein SCUBE2. The limiting
partner on the membrane side is DISP1, and PMID 34845226 (Li, Wang,
Wierbowski et al., Nat Commun 2021;12:6966; cryo-EM of human Disp1 before
and after cleavage and in complex with lipid-modified Shh, with
structure-guided release assays) gives the regulator: Disp is an
RND-family small-molecule transporter that catalyses extracellular
release of palmitate- and cholesterol-modified Hh ligands, and its
function requires FURIN-mediated proteolytic cleavage of its
extracellular domain, which opens that domain and removes steric
hindrance to Shh binding. So the chain of limits is FURIN, then cleaved
DISP1, then SCUBE2.

How this reaches the rest of the cell. FURIN is the `active_furin` pool
l06_cdh1_cleavage owns and supplies, already shared with cadherin
prodomain removal, factor VII maturation and the LTBP latent complexes;
it is read here and retained, as a protease should be. Release spends one
surface ligand and one SCUBE2 per event and leaves DISP1 in place, so
release competes with the GPC5 carriage of l02_gpc5 for the same
`shh_dual_surface` pool under that pool's existing policy -- two routes
off the producing membrane, one shed with a glypican ectodomain and one
handed to a soluble carrier. The SHH released this way then docks PTCH1,
forming the same `apposed_ptch1_dual_shh` complex that l01_smo_entry
reads to let SMO into the cilium, and the carrier comes back empty for
the next ligand: SCUBE2 is the recycled partner, DISP1 the retained
catalyst. Compare engaged PTCH1 and ciliary SMO at matched surface SHH
across FURIN and SCUBE2 supply, and against GPC5 and NOTUM.

Quantities. Measured: none. PMID 34845226 is structural and its release
assays are comparative, and the two event references are reviews, so no
rate or affinity is transferred. Borrowed: the 1/(U T) unit FURIN
processing scale used for the LTBP precursors in l06_ltbp4_lap; the
1/(U T) PTCH1 handoff and 2 T residence that l02_gpc5 and l01_smo_entry
use, so the two routes to PTCH1 are compared on equal terms; the 10 T
surface lifetime used for FZD5 and GPC5 for the DISP1 forms; and the 20 T
extracellular lifetime l02_gpc5 assumes for a released carrier complex.
Assumed: the 1/(U U T) ternary release scale, one ligand, one SCUBE2 and
one DISP1 per event, and that cleaved DISP1 handles all three ligands
alike -- PMID 34845226 resolves only Shh, and the family transfer to IHH
and DHH follows the same assumption l11_ihh already makes for HHAT.
Limiting cases: the storage platforms and Hh multimerisation PMID
34515747 describes are not modeled, so release is written as a
single-ligand reaction and any cooperativity from clustering is absorbed
into the rate; the Na+ gradient an RND transporter runs on is not
debited, since no stoichiometry for Hh release is reported and the
extracellular ion pools of l10_nak are clamped rather than metered; and
only the SHH complex has a receptor step here, because
`apposed_ptch1_dual_shh` is SHH-specific in this cell, so the IHH and DHH
complexes end in extracellular loss and their reception is unresolved
rather than absent. Implemented without execution on an illustrative U,T
scale, conditional on supplied DISP1 and SCUBE2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_smo_entry import complex_shh
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_hhat import surface as dhh_surface
from runs.contributions.l11_ihh import surface as ihh_surface
from runs.contributions.l11_shh import surface as shh_surface
from runs.contributions.l12_hhip import receptor as ptch1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DispActivation(Component):
    source = (
        "PMID 34845226: hDisp1 function requires FURIN-mediated "
        "cleavage of its extracellular domain, which opens the domain "
        "and removes steric hindrance to Shh binding; the cryo-EM "
        "structures are of the uncleaved and cleaved protein. One cut "
        "per molecule, irreversible, with the released propeptide not "
        "tracked as a separate species because the structures do not "
        "assign it a fate. Borrow the 1/(U T) unit FURIN processing "
        "scale of l06_ltbp4_lap. FURIN is read and retained: a "
        "protease is not consumed by its substrate, and the shared "
        "active_furin pool keeps its supply and loss with "
        "l06_cdh1_cleavage. No cleavage site or kinetics are claimed."
    )
    pro: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    processing = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(rate=processing * enzyme * pro,
                   per_cycle=[move(1, pro, mature)], publish_extent=True)


class LigandRelease(Component):
    source = (
        "PMID 34845226: Disp catalyses extracellular release of "
        "palmitate- and cholesterol-modified Hh from producing cells "
        "and binds lipid-modified Shh directly. PMID 34515747 and the "
        "event's two reviews (PMID 23719536, PMID 21257310) for the "
        "soluble SCUBE2 acceptor that the tethered ligand is handed "
        "to. Assume a ternary encounter at 1/(U U T), one ligand and "
        "one SCUBE2 per event, with cleaved DISP1 retained as the "
        "catalyst. Both lipids stay on the released ligand, as "
        "l02_gpc5 also assumes for its carried form; SCUBE2 is what "
        "makes the lipidated protein soluble, not loss of the lipids. "
        "No release rate is reported, and Hh multimerisation into "
        "storage platforms is absorbed into this coefficient."
    )
    tethered: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    carried: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=activity * transporter * tethered * acceptor,
                    per_cycle=[move(1, tethered, carried), spend(1, acceptor)],
                    publish_extent=True)


class CarrierHandoff(Component):
    source = (
        "Borrow the 1/(U T) handoff to PTCH1 that l02_gpc5 uses for "
        "the glypican carrier, itself the effective PTCH1 recognition "
        "scale of l01_smo_entry, so the two routes onto the receptor "
        "are compared on equal terms. One SHH per effective PTCH1, "
        "ligand retained on the receptor, and SCUBE2 returned empty "
        "to the soluble pool. The receiving surface is treated as "
        "apposed, as in l01_smo_entry; no diffusion distance or "
        "gradient is represented, which is the main thing this "
        "omits from the morphogen biology both reviews describe."
    )
    carried: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    handoff = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(rate=handoff * carried * receptor,
                    per_cycle=[move(1, carried, acceptor), move(1, receptor, engaged)],
                    publish_extent=True)


# Pro and cleaved DISP1 each count once in the transporter balance; the cleaved
# form carries no propeptide. Each carried complex holds one SCUBE2 and one
# dual-lipid ligand, and a delivery leaves one SCUBE2 free and one PTCH1
# engaged with the ligand still on it.
pro, mature, acceptor = (cell.stock(cytosol, name, U) for name in
                         ("surface_pro_disp1", "surface_cleaved_disp1", "extracellular_scube2"))
shh_carried, ihh_carried, dhh_carried = (cell.stock(cytosol, name, U) for name in
                                         ("scube2_dual_shh", "scube2_dual_ihh", "scube2_dual_dhh"))
states = (pro, mature, acceptor, shh_carried, ihh_carried, dhh_carried)
parts: tuple[Component, ...] = (
    # Cleavage competes with retirement on the pro form; the three ligands and
    # retirement compete for SCUBE2; handoff competes with loss on the SHH
    # complex. Surface SHH keeps shh_dual_surface_access from l11_shh and PTCH1
    # keeps ptch1_ligand_access from l01_smo_entry.
    *(Access(pool=pool).named(label) for pool, label in (
        (pro, "l11b_pro_disp1_access"),
        (acceptor, "l11b_scube2_access"),
        (shh_carried, "l11b_scube2_shh_access"),
    )),
    DispActivation(pro=pro, enzyme=furin, mature=mature).named("l11b_disp1_furin_cleavage"),
    *(LigandRelease(tethered=tethered, transporter=mature, acceptor=acceptor,
                    carried=carried).named("l11b_" + label + "_scube2_release")
      for tethered, carried, label in ((shh_surface, shh_carried, "shh"),
                                       (ihh_surface, ihh_carried, "ihh"),
                                       (dhh_surface, dhh_carried, "dhh"))),
    CarrierHandoff(carried=shh_carried, receptor=ptch1, engaged=complex_shh,
                   acceptor=acceptor).named("l11b_scube2_shh_to_ptch1"),
    synthesis(pro, 0 * U / T, source=(
        "Optional producing-cell DISP1 cohort. Zero by default, as for the "
        "ligands themselves: no DISP1 abundance is supplied by the packet "
        "and PMID 34845226 works with overexpressed protein.")),
    degradation(pro, 0.1 / T, source=(
        "Borrow the 10 T surface lifetime used for FZD5 and for GPC5 in "
        "l02_gpc5. Uncleaved DISP1 is retired on the same scale as cleaved.")),
    degradation(mature, 0.1 / T, source=(
        "Same 10 T surface lifetime as the pro form. PMID 34845226 does not "
        "compare the stability of the two, so equal loss is assumed.")),
    synthesis(acceptor, 0 * U / T, source=(
        "Optional soluble SCUBE2 supply. Zero by default: PMID 34515747 "
        "treats SCUBE2 as a recruited release factor whose level sets how "
        "much ligand leaves, which is the comparison this route supports.")),
    degradation(acceptor, 0.05 / T, source=(
        "Borrow the 20 T extracellular lifetime l02_gpc5 assumes for a "
        "released carrier. Free SCUBE2 is retired on that scale.")),
    *(degradation(carried, 0.05 / T, source=(
        "Borrow the 20 T extracellular lifetime of the released GPC5 carrier "
        "in l02_gpc5. Its ligand and both lipids leave with it; no return to "
        "the producing surface is modeled."))
      for carried in (shh_carried, ihh_carried, dhh_carried)),
)
# Empty by default on both conditional inputs; the ligands arrive only from the
# conditional precursor pulses l11_shh, l11_ihh and l11_hhat own.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

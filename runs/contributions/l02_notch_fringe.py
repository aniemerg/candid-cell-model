"""R-HSA-1912355. PMID 24803430 human NOTCH1 EGF11-13 binding
assays support enhanced DLL1 recognition after EGF12 O-fucose
extension. Select a Golgi receptor cohort separate from generic
EGF repeats. One reporter site per receptor. Use opposing DLL1,
not this cell's own ligand. Compare S2 stubs at matched pre-NOTCH1
and different luminal UDP-GlcNAc. Retain each sugar on the exported
ectodomain. No change to cleavage rate per engaged receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_mfng as mf, l11_lfng as lf, l11_rfng as rf
from runs.contributions.l01_jag1 import JaggedContact, adam10, stub
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FringeSite(CoreM3Step):
    source = (
        "Assume EGF12 accessible to all three Fringe enzymes and "
        "match MFNG 1/(U² T) dilute transfer. No later galactose "
        "addition in this selected two-form comparison."
    )


class DeltaContact(JaggedContact):
    source = (
        "Borrow Jagged encounter, release and ADAM10 cleavage scales. "
        "Assume twofold capture increase for the extended form. "
        "Extrapolate the direction only to intact receptor."
    )


plain = golgi_stock("notch1_egf12_fuc")
marked = golgi_stock("notch1_egf12_glcnac_fuc")
ligand = cell.stock(cytosol, "opposing_dll1", U)
parts: tuple[Component, ...] = (
    Access(pool=plain).named("notch1_fringe_access"),
    # Furin in l11_notch_furin and B4GALT1 in l11_notch_galactose both draw on the extended form.
    Access(pool=marked).named("notch1_glcnac_fuc_access"),
    Access(pool=ligand).named("opposing_dll1_access"),
    *(FringeSite(active=enzyme, site=plain, product=marked, donor=mf.lumen,
                 released=mf.udp).named("notch1_" + name)
      for name, enzyme in (("mfng", mf.active), ("lfng", lf.active), ("rfng", rf.active))),
)
# Furin S1 cleavage in l11_notch_furin turns each Golgi form into its heterodimer.
# Only heterodimers are exported below, so surface delivery needs active furin.
cleaved_plain = golgi_stock("notch1_egf12_fuc_s1_heterodimer")
cleaved_marked = golgi_stock("notch1_egf12_glcnac_fuc_s1_heterodimer")
# B4GALT1 in l11_notch_galactose extends the Fringe product by one galactose. Its DLL1
# capture is kept at the GlcNAc-form scale, an assumption beside that module.
galactosylated = golgi_stock("notch1_egf12_gal_glcnac_fuc")
cleaved_galactosylated = golgi_stock("notch1_egf12_gal_glcnac_fuc_s1_heterodimer")
# ST3GAL3 in l11_notch_sialic caps the galactose. Same assumed DLL1 capture scale.
sialylated = golgi_stock("notch1_egf12_sia_gal_glcnac_fuc")
cleaved_sialylated = golgi_stock("notch1_egf12_sia_gal_glcnac_fuc_s1_heterodimer")
# Furin and ST3GAL3 both draw on the galactose-extended form.
parts += (Access(pool=galactosylated).named("notch1_gal_glcnac_fuc_access"),)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    plain, marked, ligand, cleaved_plain, cleaved_marked, galactosylated, cleaved_galactosylated,
    sialylated, cleaved_sialylated)}
# R-HSA-1912382 and, for the GlcNAc, galactose and sialic acid forms, R-HSA-1912379.
# Mature heterodimers leave for the surface below. l11_notch_tmed2 restrains
# each of these flows when Golgi p24 dimers accumulate.
deliveries: dict[str, SurfaceDelivery] = {}
# Per-form surface cohorts, exposed for files that engage another ligand
# on the same receptors, such as the JAG1 branch of l01_lfng_jag1.
surfaces: dict[str, Stock] = {}
for form_name, cargo, scale in (("fuc", cleaved_plain, 1), ("glcnac_fuc", cleaved_marked, 2),
                                ("gal_glcnac_fuc", cleaved_galactosylated, 2),
                                ("sia_gal_glcnac_fuc", cleaved_sialylated, 2)):
    key = "notch1_egf12_" + form_name
    surface, engaged, exported = states = tuple(cell.stock(cytosol, key + tail, U)
        for tail in ("_surface", "_dll1", "_neighbor_ectodomain"))
    start.update({s: 0 * U for s in states})
    surfaces[form_name] = surface
    deliveries[form_name] = SurfaceDelivery(arrived=cargo, exposed=surface).named(key + "_delivery")
    parts += (
        deliveries[form_name],
        DeltaContact(ligand=ligand, receptor=surface, engaged=engaged, protease=adam10,
                     remaining=stub, exported=exported, capture=scale / (U * T)).named(key + "_capture"),
        Access(pool=engaged).named(key + "_access"),
        Access(pool=surface).named(key + "_surface_access"),
    )

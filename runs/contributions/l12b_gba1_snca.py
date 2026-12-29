"""Membrane-bound alpha-synuclein in the lysosome holds GBA1 inactive.

UPB-P04062-P37840 (UniProtKB 2026_04, P04062 SUBUNIT). PMID 23266198
(Yap 2013, Mol Genet Metab 108:56; purified proteins on unilamellar
vesicles under lysosomal conditions, fluorescence and energy
transfer). Membrane-bound, alpha-helical alpha-synuclein interacts
with glucocerebrosidase and the complex inhibits the enzyme. It acts
as a mixed inhibitor with an apparent IC50 in the submicromolar
range. PMID 24070323 (Yap 2013, Biochemistry 52:7161; in vitro):
saposin C displaces alpha-synuclein from the enzyme in solution and
on lipid vesicles and protects it against the inhibition.

State that matters: the 1:1 complex of membrane GBA1 with
membrane-bound alpha-synuclein. Enzyme: GBA1 of l09_gba1. Substrate
that responds: lumenal glucosylceramide, with less ceramide and
glucose formed. Saposin C released by prosaposin processing in
l02_psap speeds release of the enzyme, so cathepsin D and prosaposin
supply now reach GBA1 through this route.

Reconcile locations: alpha-synuclein is listed as cytoplasmic and
GBA1 on the lysosome membrane. The contact needs alpha-synuclein
inside the lysosome, where it arrives for degradation. Delivery from
the soluble pool of l11_snca is an effective first-order step that
is off by default. That pool is the presynaptic one, so a nonzero
delivery stands for the neuronal soma route and its transport is
lumped. HSPA8, LAMP2A occupancy and import cost stay with the GAPDH
route of l02_lamp2a and are not charged here.

In vitro only. No cell measurement is claimed and nothing about
aggregated or disease forms is modeled.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_psap import c as saposin_c, lysosome, protease
from runs.contributions.l09_gba1 import active
from runs.contributions.l11_snca import free
from runs.nuclear_inventory import cell


class SynucleinHold(Component):
    source = (
        "PMID 23266198 and 24070323, direction only. The submicromolar "
        "IC50 has no mapping to U and is not used. Assumed: one "
        "alpha-synuclein per GBA1, 1/(U T) capture and 2 T residence, "
        "no activity while held (the limit of mixed inhibition in "
        "which the bound enzyme is silent, with the shift in apparent "
        "substrate affinity unresolved), and 1/(U T) displacement at "
        "unit saposin C. Saposin C is read and not consumed, since "
        "l09_gba1 already folds saposin use into its turnover. "
        "Clearance of free lumenal alpha-synuclein by cathepsin D is "
        "recalled from Sevlever 2008, Biochemistry 47:9678, not "
        "re-read here, at an assumed 0.1/(U T). Held enzyme and held "
        "alpha-synuclein are outside both losses until released."
    )
    cytosolic: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    # Zero keeps the route silent. Try 0.05/T, the free loss in l11_snca.
    delivery = parameter(0 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    displacement = parameter(1 / (U * T), nonnegative=True)
    proteolysis = parameter(0.1 / (U * T), nonnegative=True)
    arrive = cycle(rate=delivery * cytosolic,
                   per_cycle=[spend(1, cytosolic), form(1, inhibitor)], publish_extent=True)
    hold = cycle(rate=binding * enzyme * inhibitor,
                 per_cycle=[move(1, enzyme, held), spend(1, inhibitor)], publish_extent=True)
    part = cycle(rate=off * held, per_cycle=[move(1, held, enzyme), form(1, inhibitor)])
    displace = cycle(rate=displacement * held * activator,
                     per_cycle=[move(1, held, enzyme), form(1, inhibitor)], publish_extent=True)
    clear = cycle(rate=proteolysis * protease * inhibitor,
                  per_cycle=[spend(1, inhibitor), form(1, fragments)], publish_extent=True)


inhibitor, held, fragments = states = tuple(cell.stock(lysosome, name, U) for name in (
    "lysosomal_membrane_snca", "gba1_snca", "lysosomal_snca_peptide_equivalents",
))
# Membrane GBA1 has its policy in l09_gba1 and soluble alpha-synuclein
# in l11_snca. The three new pools are drawn by this component alone.
parts: tuple[Component, ...] = (
    SynucleinHold(cytosolic=free, inhibitor=inhibitor, enzyme=active, held=held,
                  activator=saposin_c, protease=protease,
                  fragments=fragments).named("l12b_gba1_snca_hold"),
)
# Compare lumenal glucosylceramide, ceramide and glucose at equal GBA1
# as lysosomal alpha-synuclein, saposin C or cathepsin D varies. Count
# held in the GBA1 and alpha-synuclein totals and fragments in the
# alpha-synuclein total. Absent by default.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

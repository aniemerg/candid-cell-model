"""MTTP lipidates apoB-100, which is what makes the hepatic pre-VLDL branch run.

Reactome R-HSA-8866329 "MTTP lipidates APOB-100, forming a pre-VLDL" (human
release 99, VLDL assembly). l11_mttp builds the MTTP-P4HB cohort and its
transfer cycles for the intestinal apoB-48 allotment; l01_apob100_exit builds
the full-length hepatic branch from pre-VLDL through TALI:TANGO1 selection,
SURF4/SAR1B/COPII packaging and secretion, and says in as many words that it
assumes MTP permissive and starts from a separate pre-VLDL allotment. The
consequence was that `apob100_hepatic_lipid_allotment` had no producer at
all: it is declared, started at zero and only consumed by ParticleSupply, so
no hepatic particle could ever form. This module is the missing step, and it
makes MTTP and its lipid substrates the limit on that whole branch.

Measured, and it shapes the answer. The queue's hepatocyte proteome
(Niu et al., PMID 35579278, EV2 Tab3, primary human hepatocytes, estimated
median of three) puts MTTP P55157 at 4.81e6 copies/cell against APOB P04114
at 3.3e5, so in liver the transfer protein is in large excess over the
chains it lipidates. The limiting input is therefore the lipid, not the
enzyme, and that is how this is built: the enzyme is read and retained while
ER PC and the neutral lipid pool are consumed. No copy number is converted to
U here, since compartment, active fraction and ploidy are unresolved; the
ratio is used only to choose which partner limits. Mathieson et al.
(PMID 29449567) give MTTP a 169.6 and 169.8 h half-life, long by comparison
with other secretory machinery, which is consistent with l11_mttp's assumed
10 T lifetime but is not mapped onto T.

Borrowed, not re-derived: the two-step transfer form and its rates come from
LipidProvision in l11_mttp (P55157 RHEA:38571, PMID 22121032 for ortholog
phospholipid and neutral lipid transfer) -- PC first to a luminal particle
pool, then one neutral lipid loaded per allotment, at 1/(U T) and
1/(U U T). The component is rewritten here rather than instantiated because
LipidProvision also carries the single allocation policy on the neutral
lipid pool; a second instance would be a second policy on that stock. That
policy stays in l11_mttp, and this module adds none. The MTTP cohort,
its supply and its loss also stay in l11_mttp, so the hepatic branch runs
only when that module's pulse supplies enzyme, exactly as the intestinal one
does, and changing MTTP there now moves both branches together.

Assumed: one PC and one neutral lipid tracer per allotment, as in l11_mttp,
which is a tracer convention and not a VLDL composition; a separate luminal
PC intermediate for the hepatic branch, so intestinal and hepatic particles
do not share a half-loaded pool; and that initial lipidation is irreversible
on this timescale. The second-step lipidation that converts pre-VLDL to a
mature VLDL particle, apoB-100 degradation when lipid is short, and any
PDI-dependent folding requirement are left out rather than set to zero.

What another component sees. ER PC and the neutral lipid pool fall while the
hepatic allotment rises; ParticleSupply in l01_apob100_exit then spends that
allotment with one apoB-100 chain from l04_apob to form pre-VLDL, which
TALI:TANGO1 selects and COPII exports to secreted VLDL, which in turn is what
the apoB receptor route of l08_apobr_vldl and the lipase route of l08_lipc
see. So MTTP abundance and ER lipid supply now reach secreted VLDL through
an unbroken chain that previously started empty.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_apob100_exit import lipid
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l11_mttp import enzyme
from runs.contributions.l12_tmem68 import tag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepaticLipidation(Component):
    source = (
        "R-HSA-8866329. Repeat the two transfer cycles of LipidProvision in "
        "l11_mttp at its 1/(U T) PC transfer and 1/(U U T) neutral lipid "
        "loading, for the full-length chain instead of apoB-48. The enzyme "
        "is read and retained, which the hepatocyte MTTP:APOB ratio of "
        "PMID 35579278 supports as the non-limiting partner. No share on "
        "the neutral lipid pool: its one policy is in l11_mttp. Rapid "
        "leaflet access, implicit final fusion and buffered water, as there."
    )
    enzyme: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    luminal: Stock = reads_amount(U)
    neutral: Stock = reads_amount(U)
    allotment: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=transfer * enzyme * pc, per_cycle=[move(1, pc, luminal)],
                  publish_extent=True)
    fill = cycle(rate=loading * enzyme * luminal * neutral,
                 per_cycle=[move(1, luminal, allotment), spend(1, neutral)],
                 publish_extent=True)


luminal = cell.stock(cytosol, "hepatic_er_luminal_particle_pc", U)
route = HepaticLipidation(enzyme=enzyme, pc=er_pc, luminal=luminal, neutral=tag,
                          allotment=lipid).named("l08b_apob100_lipidation")
# The half-loaded hepatic pool is drawn only by `fill`, so it needs no
# policy. The allotment it feeds is declared and started in
# l01_apob100_exit, the enzyme in l11_mttp, the neutral lipid in
# l12_tmem68 with its policy in l11_mttp, and ER PC in l01_pitpna, which
# now carries the policy this second draw made necessary.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {luminal: 0 * U}

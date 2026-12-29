"""Peroxide-dependent FOXO3 acetylation and its SIRT1 reversal.

Reactome R-HSA-9620515 (release 99, nucleoplasm): KAT2B or EP300
acetylates FOXO3 under oxidative stress, acetyl-CoA -> CoA. Brunet et
al. 2004 (Science 303:2011, PMID 14976264), mammalian cells treated
with hydrogen peroxide: stress raises FOXO3 acetylation and SIRT1
binding. SIRT1 deacetylates FOXO3, strengthening cell-cycle arrest
and stress-resistance targets and weakening death targets. The paper
is used for direction. No rate or occupancy is taken from it.

Model. Nuclear available FOXO3 (l04_foxo3) is the substrate. Free
p300 (l07_auts2) and the PCAF complex (l05_pcaf989, KAT2B catalytic)
are retained catalysts, each write moving one acetyl from the shared
nuclear acetyl-CoA of l07_saga to CoA. Cytosolic hydrogen peroxide
(l05_catalase) is read as the stress input and is not consumed. SIRT1
(l07_sirt1) returns the unmodified form with one nuclear NAD+ per
acetyl, forming nicotinamide and O-acetyl-ADP-ribose in the pools
other sirtuin reactions use.

What distinguishes the changed form. Acetylated FOXO3 leaves the
available pool, so the catalase response of l04_foxo3, YWHAZ export
and the PAX7 site of l01_pax7 all see less FOXO3. Less inducible CAT
RNA means slower peroxide removal while stress lasts. SIRT1 and NAD+
restore the pool and compete with H4K16 and clock substrates for
that NAD+. Sum available + acetylated + exported + promoter-held for
FOXO3.

Assumed. One tracked acetyl per FOXO3, with sites unresolved. Full
loss of the catalase response on acetylation is an upper bound: the
measured effect is a shift between target classes. Death targets of
the acetylated form are not represented and are unknown, not zero.
Stress signaling between peroxide and the writers is lumped into one
saturable term. Default peroxide and acetyl-CoA are zero, so the
route is silent without them. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_saga as saga, l07_sirt1 as s
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_pcaf989 import enzyme as pcaf
from runs.contributions.l07_auts2 import p300
from runs.nuclear_inventory import cell, nucleus


class StressAcetylation(Component):
    source = (
        "R-HSA-9620515, PMID 14976264. Enzyme, FOXO3 and acetyl-CoA drive "
        "the write and the enzyme is retained. Borrow the 0.3/(U T) "
        "CREBBP/p300 histone scale of l07_auts2, with donor explicit, for "
        "both writers. Equal rates are assumed to isolate enzyme amount. "
        "Assume half-maximal stress at 0.5 U peroxide. The term absorbs "
        "unmodeled stress kinases and partner recruitment."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    write = cycle(
        rate=activity * enzyme * substrate * donor * signal / (signal + 0.5 * U),
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, product), form(1, coa)],
        publish_extent=True,
    )


class FoxoDeacetylation(s.H4K16Turnover):
    source = (
        "PMID 14976264: SIRT1 deacetylates FOXO3. Borrow the H4K16 scale "
        "of 0.5/(U² T) for one acetyl, as l10_pgc1a does. One NAD+ per "
        "acetyl removed. Stress-dependent SIRT1 binding is not separated."
    )


acetylated = cell.stock(nucleus, "acetyl_foxo3", U)
# FOXO3, acetyl-CoA and NAD+ keep their one sharing policy each, in
# l01_pax7, l07_pcaf and l02_sirt2. Only SIRT1 draws the acetylated form.
parts: tuple[Component, ...] = (
    *(StressAcetylation(enzyme=writer, substrate=foxo3, product=acetylated, donor=saga.acetyl_coa,
                        coa=saga.coa, signal=peroxide).named(f"l04_foxo3_acetylation_by_{label}")
      for label, writer in (("ep300", p300), ("kat2b", pcaf))),
    FoxoDeacetylation(enzyme=s.sirt1, modified=acetylated, available=foxo3, cofactor=s.nad,
                      released=s.nicotinamide, acetyl_product=s.acetyl_adpr).named("l04_foxo3_sirt1_erase"),
)
start: dict[Stock, Quantity] = {acetylated: 0 * U}

"""R-HSA-1497855, ascorbate reduces the BH3 radical back to BH4. This
cell oxidized BH4 only the enzymatic way, through the 4a-carbinolamine
of l05_spr and the quinonoid form that PCBD1 and QDPR recycle
(l07_pcbd1). The one-electron branch was missing: superoxide takes a
single electron from BH4 and leaves the trihydrobiopterin radical,
which either gets that electron back from ascorbate or is lost to the
quinonoid form. This adds both fates.

What limits the step: the radical itself, set by cytosolic superoxide
(l03_sod1, which SOD1 competes for), and cytosolic ascorbate (l11_svct1,
shared with the CYBRD1 and cytochrome b561 routes). How that changes
the next use of the product: rescued BH4 returns to the pool that NOS3
coupling (l10_enos_hsp90_akt, l07_klf2) and AGMO (l11_agmo) draw on,
while an unrescued pair of radicals disproportionates to one BH4 and
one quinonoid dihydrobiopterin, which only comes back through QDPR with
its NADH cost. So ascorbate decides how much of this branch is free and
how much is paid for. The monodehydroascorbate it leaves joins the pool
the cytochrome b561 reductases regenerate.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_sod1 import radical as superoxide
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_spr import bh4
from runs.contributions.l09_cyb561a3 import radical as monodehydro
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_agmo import oxidized as quinonoid
from runs.contributions.l11_svct1 import inside as ascorbate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RadicalRescue(Component):
    source = (
        "PMID 12692136 (Kuzkaya 2003, purified components) ascorbate "
        "does not prevent peroxynitrite oxidation of BH4 but reduces "
        "the BH3 radical back to BH4 and so keeps the cofactor "
        "available, as recalled and not re-read here; PMID 11243424 "
        "and PMID 11827745 are the event's other references and are "
        "not re-read either. Measured in those studies but not used "
        "here: absolute second-order rate constants, which this cell "
        "has no concentration scale for. Assumed: one electron per "
        "step with protons buffered; 1/(U T) oxidation by superoxide "
        "with one hydrogen peroxide formed, the dilute scale this "
        "cell uses for radical chemistry; a tenfold faster 10/(U T) "
        "rescue by ascorbate, since the rescue outruns the "
        "alternative in those experiments; and 1/(U T) "
        "disproportionation of two radicals into one BH4 and one "
        "quinonoid dihydrobiopterin. Those three coefficients are the "
        "replaceable part. Peroxynitrite itself is not a stock of "
        "this cell, so superoxide stands for the one-electron "
        "oxidant, which leaves nitric oxide out of this branch."
    )
    cofactor: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    donor_radical: Stock = reads_amount(U)
    quinonoid: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * T), nonnegative=True)
    rescue = parameter(10 / (U * T), nonnegative=True)
    disproportionation = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=oxidation * cofactor * oxidant,
                    per_cycle=[move(1, cofactor, radical), spend(1, oxidant),
                               form(1, peroxide)],
                    publish_extent=True)
    reduce_back = cycle(rate=rescue * radical * donor,
                        per_cycle=[move(1, radical, cofactor), spend(1, donor),
                                   form(1, donor_radical)],
                        publish_extent=True)
    disproportionate = cycle(rate=disproportionation * radical * radical,
                             per_cycle=[spend(2, radical), form(1, cofactor),
                                        form(1, quinonoid)],
                             publish_extent=True)


# Owned here: the trihydrobiopterin radical, spent by two steps, so it
# carries its policy here. BH4 keeps its owner (l05_spr) and the one
# policy on it in l07_klf2; superoxide keeps l03_sod1 with
# cytosol_superoxide_access; cytosolic ascorbate keeps l11_svct1 with
# cytosolic_ascorbate_access in l06_cybrd1; monodehydroascorbate,
# hydrogen peroxide and the quinonoid form keep theirs.
radical = cell.stock(cytosol, "trihydrobiopterin_radical", U)
parts: tuple[Component, ...] = (
    RadicalRescue(cofactor=bh4, oxidant=superoxide, radical=radical, peroxide=peroxide,
                  donor=ascorbate, donor_radical=monodehydro,
                  quinonoid=quinonoid).named("l06_bh4_radical_rescue"),
    Access(pool=radical).named("l06_bh3_radical_access"),
)
start: dict[Stock, Quantity] = {radical: 0 * U}

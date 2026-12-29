"""Q9UK28 TMEM59L (BSMAP). Golgi retention of APP before the TGN.

PMID 20427278 (transfected human cell lines): Golgi-localized TMEM59
inhibits complex N- and O-glycosylation of APP, retains APP in the
Golgi and lowers its cleavage by alpha- and beta-secretase, which act
at the surface and in endosomes. The prion protein is affected too.
Secretion of soluble proteins is not. UniProt cites the same study
for the homolog TMEM59L. No physical TMEM59L:APP complex is reported
and the glycosylation enzymes involved are not identified.

Coded here: immature APP in the Golgi matures at a first-order rate
into the TGN pool that AP-4 sorts to endosomes (l09_ap4_app). TMEM59L
lowers that rate with a saturating response and is not consumed. So
more TMEM59L moves APP from the TGN and endosomal pools back to the
Golgi pool, and AP-4 carries less APP while keeping more free coat
for ATG9A (l11_rusc2). Sugars added during maturation are not
counted here, so UDP-sugar use by this cohort is unknown, not zero.
Ubiquitous TMEM59 would act alike and has no stock yet. The effect
was seen on overexpression; its size at native levels is unknown.
APP arrival and TMEM59L are both conditional at zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_ap4_app import app
from runs.protein_turnover import degradation, synthesis


class RetainedMaturation(Component):
    source = (
        "PMID 20427278. Assume 1 T mean Golgi maturation without the "
        "modulator and a half-effect at 1 U TMEM59L. Both assumed; "
        "only the direction is measured. One APP in, one APP out."
    )
    immature: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    modulator: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    finish = flow(source=immature, target=mature,
                  rate=rate * immature * half / (half + modulator), publish_total=True)


immature = golgi_stock("immature_app")
tmem59l = golgi_stock("tmem59l")
parts: tuple[Component, ...] = (
    RetainedMaturation(immature=immature, mature=app,
                       modulator=tmem59l).named("l02_tmem59l_app_maturation"),
    synthesis(immature, 0 * U / T, source="Conditional arrival of core-glycosylated APP from the ER."),
    synthesis(tmem59l, 0 * U / T, source="Optional Golgi TMEM59L supply."),
    degradation(tmem59l, 0.05 / T, source="Assume a 20 T Golgi membrane protein lifetime."),
)
# Count APP across this Golgi pool and the l09_ap4_app TGN, bound and
# endosomal pools. Vary TMEM59L at a fixed APP pulse and compare them.
start: dict[Stock, Quantity] = {immature: 0 * U, tmem59l: 0 * U}

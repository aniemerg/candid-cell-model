"""Q96SN8 with Q99996. PMID 20466722: the conserved CM2 motif at
the CDK5RAP2 C terminus binds AKAP450 and is needed for CDK5RAP2
at the Golgi, and with pericentrin for its centrosomal attachment.
PMID 21135143: the CM1 region of CDK5RAP2 binds gamma-TuRC.

l02_akap9 docks AKAP450 on GM130 and loads a gamma ring, and
l12_cm_mmg retains that ring through myomegalin. Add the paralog
route. Mobile CDK5RAP2 joins a loaded Golgi AKAP450 template and
holds the ring there. The ring keeps nucleating from soluble dimers.

Mobile CDK5RAP2 is the pool that CEP72/SPAG5 satellites carry to
the centrosome in l12_cep72. A unit held at the Golgi is not
delivered, so centrosomal CDK5RAP2, CEP152 positioning, WDR62
recruitment and LRRK1-marked mitotic rings see less of it. CM-MMG
and CDK5RAP2 compete for the same loaded templates.

Vary Golgi AKAP450 or GM130 at fixed mobile CDK5RAP2 and compare
centrosomal scaffold and Golgi template occupancy. Held counts one
GM130, AKAP450 and CDK5RAP2 and fourteen gamma equivalents. Binding
order is not claimed. l02_akap9 owns AKAP450 loss, including its
use of the PMID 29449567 half-lives.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_akap9 import loaded, polymer, soluble
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l12_cep72 import mobile
from runs.contributions.l12_cm_mmg import RetainedTemplate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiCdk5rap2(BAF45Binding):
    source = (
        "PMID 20466722 gives CM2-dependent AKAP450 binding and Golgi "
        "localization, no kinetics. Assumed: one CDK5RAP2 per loaded "
        "template, 1/(U T) capture and 2 T dwell as for CM-MMG, "
        "release before ring departure."
    )


class GolgiCdk5rap2Template(RetainedTemplate):
    source = (
        "Keep the l02_akap9 growth coefficient per gamma equivalent. "
        "CM1 stimulation of nucleation (PMID 21135143) is not added "
        "as a multiplier, matching l12_lrrk1 and l01_cdk5rap2."
    )


held = cell.stock(cytosol, "gm130_akap450_cdk5rap2_gamma_ring", U)
parts: tuple[Component, ...] = (
    GolgiCdk5rap2(scaffold=loaded, partner=mobile, assembled=held).named("l01_golgi_cdk5rap2_capture"),
    GolgiCdk5rap2Template(ring=held, dimers=soluble, lattice=polymer).named("l01_golgi_cdk5rap2_growth"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

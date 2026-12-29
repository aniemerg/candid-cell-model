"""Q9P209 with Q15154. PMID 19536135: Cep72 is a PCM-1 partner on
centriolar satellites and is needed for centrosomal Kizuna and
CG-NAP. PMID 26297806: satellite CEP72 with SPAG5 localizes
CDK5RAP2 to the centrosome, upstream of CEP152, WDR62 and CEP63.

l12_cep72 supplies CEP72/SPAG5 satellite sets whole. Resolve the
step before that. A mobile CEP72/SPAG5 unit must take one PCM1
satellite site to become a delivery-competent set, and returns the
site when it leaves. PCM1 sites are the shared pool of
l12_c2cd3_capture, so CEP72 now competes for them with C2CD3,
BBS4, OFD1, CEP290 and the other satellite clients, and PCM1
supply in l06_pcm1_supply sets how much CDK5RAP2 can be delivered.

At fixed mobile CDK5RAP2 vary PCM1 sites or CEP72 and compare
centrosomal CDK5RAP2, CEP152 positioning and satellite BBS4. A set
counts one CEP72/SPAG5 unit and one PCM1 site, also while it
carries CDK5RAP2. Sets supplied directly are taken to include
their site. l06_pcm1_supply owns PCM1 loss, so the PMID 29449567
half-lives of 31.5 and 28.8 h are not applied again.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3_capture import slots
from runs.contributions.l12_cep72 import satellite
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SatelliteResidence(SkaPairing):
    source = (
        "PMIDs 19536135 and 26297806 give PCM1-dependent satellite "
        "residence, no affinity. Assumed: one PCM1 site per unit, "
        "1/(U T) capture and 2 T residence as for the other "
        "satellite clients. Only a set without cargo can leave."
    )


mobile = cell.stock(cytosol, "mobile_cep72_spag5", U)
parts: tuple[Component, ...] = (
    SatelliteResidence(first=mobile, second=slots, pair=satellite).named("l01_cep72_pcm1_residence"),
    Access(pool=mobile).named("l01_mobile_cep72_spag5_access"),
    synthesis(mobile, 0 * U / T, source="Optional CEP72/SPAG5 supply. No Translation makes it."),
    degradation(mobile, 0.05 / T, source="Assume a 20 T mobile lifetime. Satellite sets are protected."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U}

"""Q8NI29 FBXO27. Which client does this glycan-reading SCF adaptor tag?

PMID 18203720: FBXO27 belongs to a lectin family of F-box proteins
that bind glycoproteins and form SCF complexes (GO:0019005 IDA).
PMID 28743755 (human cells): FBXO27 is N-myristoylated and membrane
bound, and SCF-FBXO27 ubiquitinates luminal glycoproteins such as
LAMP2 once lysosomal membrane damage exposes them to the cytosol,
which recruits the autophagy machinery to the damaged lysosome.

Client: an exposed lysosomal glycoprotein patch. It exists only
after damage, so it enters as a pulse set in the scenario and is
zero otherwise. FBXO27 takes one cytosolic SCF core from the pool
FBXO17 and other adaptors share. The assembled ligase spends one
charged ubiquitin package per patch. The tagged patch binds a p62
cluster and follows the shared LC3 lipidation and lysosomal fusion
route, so its lifetime in the cytosol-facing state ends in
autophagic delivery. A damage pulse thus competes with GSK3B
tagging for SCF core and donor, and with mitochondrial and CASA
cargo for p62, charged LC3, phagophore PE and fusion capacity.

FBXO27 supply is conditional at zero for its restricted tissue
expression. Galectin and other damage sensors are not coded. One
patch stands for one tagged glycoprotein cluster, not a lysosome.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l03_sqstm1 import MitochondrialClustering, receptor
from runs.contributions.l09_fbxo17 import core
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_kdm2a import ScfAssembly
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DamagedLysosomeClustering(MitochondrialClustering):
    source = (
        "Borrow the p62 patch contact of l03_sqstm1: 1 T encounter "
        "at unit cluster and 2 T residence before closure, p62 "
        "travelling with cargo after closure. PMID 28743755 shows "
        "autophagy machinery recruitment, not these numbers."
    )


adaptor, active, patch, tagged, cluster, closed, delivered = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_fbxo27", "active_scf_fbxo27", "exposed_lysosomal_glycoprotein_patch",
        "ubiquitinated_lysosomal_patch", "sqstm1_lysosomal_patch",
        "closed_sqstm1_lysosomal_patch", "lysosome_delivered_damaged_patch",
    ))
parts: tuple[Component, ...] = (
    Access(pool=active).named("l02_fbxo27_access"),
    ScfAssembly(core=core, receptor=adaptor, active=active).named("l02_assemble_fbxo27"),
    Tagging(ligase=active, donor=donor, client=patch, tagged=tagged).named("l02_tag_lysosomal_patch"),
    DamagedLysosomeClustering(patch=tagged, receptor=receptor, cluster=cluster).named("l02_lysosomal_patch_p62"),
    ph.Expansion(catalyst=ph.active, cargo=cluster, charged=ph.charged, lipid=ph.lipid,
                 closed=closed).named("l02_lysosomal_patch_expansion"),
    ph.AutophagicDelivery(
        closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered, outer=ph.outer,
        available=lys.ready, spent=lys.spent,
    ).named("l02_lysosomal_patch_delivery"),
    synthesis(adaptor, 0 * U / T, source="Conditional FBXO27 expression."),
    degradation(active, 0.1 / T, source="Borrow the 10 T assembled lifetime used for SCF-FBXO17."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

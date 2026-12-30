# contacts.pml
# Lists the polar contacts across the A-B interface, with distances.
#
#   pymol -cq contacts.pml

load 2vgb_fixed.pdb, pk
remove pk and not (chain A or chain B)
remove hydrogens

python
from pymol import cmd

CUT = 3.5

print("")
print("Polar contacts across the A-B interface (N and O atoms, below %.1f A)" % CUT)
print("-" * 78)

pairs = cmd.find_pairs("chain A and elem N+O", "chain B and elem N+O", cutoff=CUT)

rows = []
for (m1, i1), (m2, i2) in pairs:
    s1 = "%s and index %d" % (m1, i1)
    s2 = "%s and index %d" % (m2, i2)
    a1 = cmd.get_model(s1).atom[0]
    a2 = cmd.get_model(s2).atom[0]
    d = cmd.get_distance(s1, s2)
    rows.append((d, a1, a2))

rows.sort(key=lambda r: r[0])
for d, a1, a2 in rows:
    print("%-16s %-6s  --  %-16s %-6s  %5.2f A" % (
        "%s %s%s" % (a1.resn, a1.chain, a1.resi), a1.name,
        "%s %s%s" % (a2.resn, a2.chain, a2.resi), a2.name, d))

print("-" * 78)
print("%d polar contacts" % len(rows))

# hydrophobic contacts between carbon atoms of the hot spots
print("")
print("Close carbon-carbon contacts across the interface (below 4.5 A)")
print("-" * 78)
cpairs = cmd.find_pairs("chain A and elem C and sidechain",
                        "chain B and elem C and sidechain", cutoff=4.5)
seen = set()
crows = []
for (m1, i1), (m2, i2) in cpairs:
    s1 = "%s and index %d" % (m1, i1)
    s2 = "%s and index %d" % (m2, i2)
    a1 = cmd.get_model(s1).atom[0]
    a2 = cmd.get_model(s2).atom[0]
    key = (a1.chain, a1.resi, a2.chain, a2.resi)
    if key in seen:
        continue
    seen.add(key)
    crows.append((cmd.get_distance(s1, s2), a1, a2))

crows.sort(key=lambda r: r[0])
for d, a1, a2 in crows[:25]:
    print("%-16s  --  %-16s  %5.2f A" % (
        "%s %s%s" % (a1.resn, a1.chain, a1.resi),
        "%s %s%s" % (a2.resn, a2.chain, a2.resi), d))
print("-" * 78)
print("%d residue pairs in hydrophobic contact" % len(crows))
python end

# figures.pml
# PyMOL figures for the PKLR interface report (project Step 4).
#
#   pymol -cq figures.pml
#
# -c runs without the window, -q quiet. The images are written as PNG
# files in the current directory.

reinitialize
load 2vgb_fixed.pdb, pk

# keep only the two chains of the interface we analysed
remove pk and not (chain A or chain B)
remove hydrogens

bg_color white
set ray_opaque_background, 1
set cartoon_transparency, 0.25
set stick_radius, 0.18
set label_size, 16
set label_color, black
set dash_color, black
set dash_gap, 0.3

hide everything
show cartoon, pk
color grey70, chain A
color palecyan, chain B

# ---------------------------------------------------------------- Figure 5
# Overview of the whole A-B interface
select ifaceA, byres (chain A within 6 of chain B)
select ifaceB, byres (chain B within 6 of chain A)

show sticks, (ifaceA or ifaceB) and sidechain
color marine, ifaceA and elem C
color salmon, ifaceB and elem C

orient ifaceA or ifaceB
turn x, -20
png fig5_interface_overview.png, width=1800, height=1350, dpi=200, ray=1

# ---------------------------------------------------------------- Figure 6
# The hot spots found by the alanine scanning
hide sticks
set cartoon_transparency, 0.6

select hotA, chain A and resi 465+454+457+568+551+570+461+453+447+438+567
select hotB, chain B and resi 465+454+457+568+551+570+461+453+447+438+567

show sticks, (hotA or hotB) and sidechain
color yellow, hotA and elem C
color orange, hotB and elem C

# polar contacts across the interface
distance xcontacts, hotA, hotB, 3.5, mode=2
color black, xcontacts

label (hotA or hotB) and name CA, "%s%s" % (resn, resi)

orient hotA or hotB
turn x, -20
png fig6_hotspots.png, width=1800, height=1350, dpi=200, ray=1

# ---------------------------------------------------------------- Figure 7
# The two sequence variants studied
hide everything
delete xcontacts
set cartoon_transparency, 0.5
show cartoon, pk
color grey70, chain A
color palecyan, chain B

select varA, chain A and resi 566+569
select varB, chain B and resi 566+569
select trp558, (chain A or chain B) and resi 558

show sticks, (varA or varB or trp558) and sidechain
color red, (varA or varB) and elem C
color green, trp558 and elem C

label (varA or varB or trp558) and name CA, "%s%s%s" % (resn, resi, chain)

orient varA or varB
turn x, -20
png fig7_variants.png, width=1800, height=1350, dpi=200, ray=1

# ---------------------------------------------------------- Figure 8 (LYS465)
# Close-up of the strongest hot spot
hide everything
set cartoon_transparency, 0.7
show cartoon, pk
color grey70, chain A
color palecyan, chain B

select k465, (chain A or chain B) and resi 465
select around465, byres ((chain A or chain B) within 5 of k465) and not k465

show sticks, (k465 or around465) and sidechain
color yellow, k465 and elem C
color wheat, around465 and elem C
distance k465contacts, k465, around465, 3.5, mode=2

label (k465 or around465) and name CA, "%s%s%s" % (resn, resi, chain)

orient k465 or around465
png fig8_lys465.png, width=1800, height=1350, dpi=200, ray=1

print "Figures written: fig5, fig6, fig7, fig8"

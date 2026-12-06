reinitialize
bg_color white
set ray_opaque_background, on
set antialias, 2
set cartoon_fancy_helices, 1
set cartoon_transparency, 0.50
set label_font_id, 7
set label_size, 20
set label_color, black
set label_outline_color, white
set label_position, (-2.2, 1.5, 0.0)
load ../prep/receptor_A_fixed.pdb, receptor
load clean_crystal.sdf, xbh_crystal
load clean_best_rigid.sdf, best_rigid
load clean_best_flex_lig.sdf, best_flex_tyr
hide everything, elem H
show cartoon, receptor
color gray85, receptor
select pocket, receptor and resi 149+168+186+189+207+208+221+236+265
show sticks, pocket
color gray70, pocket and elem C
set stick_radius, 0.11, pocket
select tyr258_cryst, receptor and resi 258
show sticks, tyr258_cryst
color magenta, tyr258_cryst and elem C
set stick_radius, 0.17, tyr258_cryst
label tyr258_cryst and name OH, "Tyr258"
show sticks, xbh_crystal
color gray25, xbh_crystal and elem C
set stick_radius, 0.22, xbh_crystal
show sticks, best_rigid
color tv_orange, best_rigid and elem C
set stick_radius, 0.22, best_rigid
zoom xbh_crystal, 5.0
ray 2400, 1800
png fig3d_sobreposicao_melhor_pose.png
hide sticks, best_rigid
show sticks, best_flex_tyr
color cyan, best_flex_tyr and elem C
set stick_radius, 0.22, best_flex_tyr
zoom xbh_crystal, 5.0
ray 2400, 1800
png fig3d_tyr258_flexivel.png
quit

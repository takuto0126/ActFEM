#!/bin/bash
# schematic: element size in vertical section with topography (ActFEM v1.5.1)
out=v1.5_meshparam_vertical
zmin=-3; zdn=-0.8; zup=1.0; zmax=3.0
gmt begin $out png,pdf E300
gmt set FONT_ANNOT_PRIMARY=9p FONT_LABEL=10p FONT_TITLE=11p MAP_TITLE_OFFSET=4p MAP_FRAME_PEN=1.2p
#---------------- (a) vertical section
gmt basemap -R-8/8/$zmin/$zmax -JX11c/7c -B+t"(a) Vertical section (x-z) with topography"
# sizebo background
echo "-8 $zmin
8 $zmin
8 $zmax
-8 $zmax" | gmt plot -Gwhite
# earth below ground (light gray) and air (ivory)
python3 -c "
import numpy as np
x=np.linspace(-8,8,321)
z=0.05*np.sin(x*1.3)+1.45*np.exp(-((x-2.3)/0.9)**2)-0.9*np.exp(-((x+5.6)/0.7)**2)+0.2*np.exp(-((x+1.5)/1.2)**2)
np.savetxt('ground.xy',np.c_[x,z],fmt='%.4f')
"
( echo "-8 $zmin"; cat ground.xy; echo "8 $zmin" ) | gmt plot -Ggray92
( echo "-8 $zmax"; cat ground.xy; echo "8 $zmax" ) | gmt plot -Givory
# inner box (sizein)
echo "-4 $zdn
4 $zdn
4 $zup
-4 $zup" | gmt plot -G198/224/252@40 -W1.5p,blue -L
# refinement ball around site 1, clipped by the box
gmt clip -R-8/8/$zmin/$zmax <<EOB
-4 $zdn
4 $zdn
4 $zup
-4 $zup
EOB
echo "-1.5 0.18" | gmt plot -Sc3.4c -G255/200/200@30
gmt clip -C
echo "-1.5 0.18 3.4c" | gmt plot -Sc3.4c -W0.8p,red,-
# ground line
gmt plot ground.xy -W1.5p,brown
# sites
echo "-1.5 0.18" | gmt plot -St0.3c -Gred -W0.5p
echo "2.3 1.50" | gmt plot -St0.3c -Gwhite -W0.8p,red
# grid-line jump zones (thin hatched bands just outside upz in/downz in)
echo "-4 $zup
4 $zup
4 1.18
-4 1.18" | gmt plot -Gorange@40 -L
echo "-4 $zdn
4 $zdn
4 -1.0
-4 -1.0" | gmt plot -Gorange@40 -L
# labels
gmt text -N -F+f9p+j <<EOT
-7.5 2.55 LM air
-7.5 -2.5 LM earth
4.3 $zup LM upz in
4.3 $zdn LM downz in
8.2 $zmax LM zmax
8.2 $zmin LM zmin
-4.0 -1.25 LT west bound
4.0 -1.25 RT east bound
EOT
gmt text -F+f9p,blue+j <<EOT
3.6 0.65 RM sizein
EOT
gmt text -F+f8p,red+j <<EOT
-1.5 0.42 CB site (A_obs)
-1.5 1.80 CB 3 sigma_obs (cut at the box)
EOT
gmt text -F+f8p,red+j <<EOT
3.4 2.17 CB site above upz in:
3.4 1.92 CB no 3-D refinement
EOT
gmt text -F+f8p+j <<EOT
0 2.55 CM .pos: sizebo outside the box (jump in orange bands)
EOT
gmt text -F+f7p,brown+j <<EOT
6.2 0.62 CB surface triangles:
6.2 0.36 CB sizein at any z
6.2 0.10 CB (2-D mesh)
EOT
# z axis note
gmt basemap -Bxa2f1+l"x" -Bya1+l"z = elevation (a.s.l.) [km], not to scale" -BWS
#---------------- (b) size along z through the site
gmt basemap -R0/1.15/$zmin/$zmax -JX5c/7c -X12.3c -Bxa0.5f0.25+l"element size" -Bya1 -BwSen+t"(b) Size in .pos along z"
python3 -c "
import numpy as np
si,sb,A,s=0.35,1.0,0.08,0.45
z0=0.18
z=np.linspace(-3,3,1201); v=np.full_like(z,sb)
inb=(z>=-0.8)&(z<=1.0)
r=np.abs(z-z0); g=np.where(r<=3*s,si-(si-A)*np.exp(-r**2/2/s**2),si)
v[inb]=g[inb]
# jump over one grid interval outside the box
up=(z>1.0)&(z<1.18); v[up]=g[np.searchsorted(z,1.0)]+(sb-g[np.searchsorted(z,1.0)])*(z[up]-1.0)/0.18
dn=(z<-0.8)&(z>-1.0); v[dn]=g[np.searchsorted(z,-0.8)]+(sb-g[np.searchsorted(z,-0.8)])*(-0.8-z[dn])/0.2
np.savetxt('prof.xy',np.c_[v,z],fmt='%.4f')
"
echo "0 $zup
1.15 $zup
1.15 1.18
0 1.18" | gmt plot -Gorange@40 -L
echo "0 $zdn
1.15 $zdn
1.15 -1.0
0 -1.0" | gmt plot -Gorange@40 -L
gmt plot -W0.8p,blue,- <<EOT
>
0 $zup
1.15 $zup
>
0 $zdn
1.15 $zdn
EOT
gmt plot prof.xy -W1.5p
gmt text -F+f7p,darkorange3+j <<EOT
0.05 1.62 LB jump within one
0.05 1.40 LB z grid interval
EOT
gmt text -F+f8p+j <<EOT
0.97 2.3 RM sizebo
0.45 0.3 LM sizein
0.11 0.18 LM A_obs
0.62 0.85 LM upz in
0.62 -0.65 LM downz in
EOT
gmt end
rm -f ground.xy prof.xy gmt.history

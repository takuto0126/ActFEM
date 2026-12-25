#!/bin/bash
# Schematic of the mesh parameters of ActFEM (manual v1.5.1, Figure 7.1)
# (a) plan view, (b) element size along x, (c) vertical section with topography,
# (d) element size along z in the 3-D background mesh (<header3d>.pos)
# usage: ./v1.5_meshparam.sh   (GMT 6 and python3 with numpy)
cd "$(dirname "$0")"
out=v1.5_meshparam
zmin=-2.5; zdn=0.5; zup=2.2; zmax=4.5; zb=0.3; zt=2.38  # zb,zt: next z grid lines
python3 - <<'PY'
import numpy as np
si,sb,A,s=0.35,1.0,0.08,0.5
xs,ys=-2.0,2.0
x=np.linspace(-8,8,321)
z=1.2+0.05*np.sin(x*1.3)+1.45*np.exp(-((x-2.3)/0.9)**2)+0.15*np.exp(-((x+2)/1.2)**2)
np.savetxt('tmp_ground.xy',np.c_[x,z],fmt='%.4f')
zs=np.interp(xs,x,z)
open('tmp_site.xy','w').write('%.4f %.4f\n'%(xs,zs))
open('tmp_peak.xy','w').write('2.3 %.4f\n'%(np.interp(2.3,x,z)+0.08))
t=np.linspace(0,2*np.pi,181)
def circ(f,x0,y0,rx,ry): np.savetxt(f,np.c_[x0+rx*np.cos(t),y0+ry*np.sin(t)],fmt='%.4f')
circ('tmp_c_plan.xy',xs,ys,3*s,3*s)
circ('tmp_c_sec.xy',xs,zs,3*s,3*s*(11/16)/(6.5/7))
p0=np.array([-1.2,-1.7]); p1=np.array([2.4,-0.5]); pts=[p0+(p1-p0)*k/3 for k in range(4)]
np.savetxt('tmp_src.xy',pts,fmt='%.4f')
with open('tmp_c_src.xy','w') as f:
    for p in pts:
        f.write('>\n'); np.savetxt(f,np.c_[p[0]+0.9*np.cos(t),p[1]+0.9*np.sin(t)],fmt='%.4f')
xx=np.linspace(-8,8,801); v=np.empty_like(xx)
for i,q in enumerate(xx):
    r=abs(q-xs)
    v[i]=(si-(si-A)*np.exp(-r**2/2/s**2) if r<=3*s else si) if abs(q)<=4 else si+(sb-si)*(abs(q)-4)/4
np.savetxt('tmp_px.xy',np.c_[xx,v],fmt='%.4f')
def g(q):
    r=abs(q-zs); return si-(si-A)*np.exp(-r**2/2/s**2) if r<=3*s else si
zz=np.linspace(-2.5,4.5,1401); w=np.full_like(zz,sb)
for i,q in enumerate(zz):
    if 0.5<=q<=2.2: w[i]=g(q)
    elif 2.2<q<2.38: w[i]=g(2.2)+(sb-g(2.2))*(q-2.2)/0.18
    elif 0.3<q<0.5: w[i]=g(0.5)+(sb-g(0.5))*(0.5-q)/0.2
np.savetxt('tmp_pz.xy',np.c_[w,zz],fmt='%.4f')
PY

box() { printf "%s %s\n%s %s\n%s %s\n%s %s\n" $1 $3 $2 $3 $2 $4 $1 $4; }

gmt begin $out png,pdf E300
gmt set FONT_ANNOT_PRIMARY=8p FONT_LABEL=9p FONT_TITLE=10p MAP_TITLE_OFFSET=3p MAP_FRAME_PEN=1.0p

#================ (c) vertical section (bottom left)
gmt basemap -R-8/8/$zmin/$zmax -JX11c/7c -B+t"(c) Vertical section (x-z) through the site"
( echo "-8 $zmin"; cat tmp_ground.xy; echo "8 $zmin" ) | gmt plot -Ggray92
( echo "-8 $zmax"; cat tmp_ground.xy; echo "8 $zmax" ) | gmt plot -Givory
box -4 4 $zdn $zup | gmt plot -G198/224/252@40 -W1.5p,blue -L
box -4 4 $zup $zt | gmt plot -Gorange@40 -L
box -4 4 $zb $zdn | gmt plot -Gorange@40 -L
box -4 4 $zdn $zup | gmt clip
gmt plot tmp_c_sec.xy -G255/200/200@30
gmt clip -C
gmt plot tmp_c_sec.xy -W0.8p,red,-
gmt plot tmp_ground.xy -W1.5p,brown
gmt plot tmp_site.xy -St0.3c -Gred -W0.5p
gmt plot tmp_peak.xy -St0.3c -Gwhite -W0.8p,red
# sea level (z = 0) and arrows: all z values are measured from sea level
printf ">\n-8 0\n8 0\n" | gmt plot -W1.0p,navy,--
printf ">\n-8 $zup\n-4 $zup\n>\n-8 $zdn\n-4 $zdn\n" | gmt plot -W0.5p,blue,.
gmt plot -Sv0.22c+s+e+h0.5 -W1.0p,navy -Gnavy <<EOT2
-7.6 0 -7.6 $zmax
-7.0 0 -7.0 $zmin
-6.6 0 -6.6 $zup
-5.8 0 -5.8 $zdn
EOT2
gmt text -N -F+f7p,navy+a+j <<EOT2
-7.75 3.3 90 CB zmax
-7.15 -1.4 90 CB zmin
-6.75 1.1 90 CB upz in
EOT2
gmt text -F+f7p,navy+j <<EOT2
-5.65 0.25 LM downz in
EOT2
gmt text -F+f7p,navy+j <<EOT2
1.5 -0.12 CT sea level (z = 0): zmax, zmin, upz in, downz in are measured from here
EOT2
gmt text -N -F+f8p+j <<EOT
-3.5 4.1 LM air
-3.5 -2.0 LM earth
4.2 $zup LM upz in
4.2 $zdn LM downz in
8.2 $zmax LM zmax
8.2 $zmin LM zmin
1.5 4.1 CM sizebo outside the box
EOT
gmt text -F+f8p,blue+j <<EOT
3.6 1.85 RM sizein
EOT
gmt text -F+f7p,red+j <<EOT
-2 1.62 CB site (A_obs)
-2 2.95 CB 3 sigma_obs (cut at the box)
3.4 3.35 CB site above upz in:
3.4 3.10 CB no 3-D refinement
EOT
gmt text -F+f7p,brown+j <<EOT
6.2 1.82 CB surface triangles:
6.2 1.58 CB sizein at any z
6.2 1.34 CB (2-D mesh)
EOT
gmt basemap -Bxa2f1+l"x" -Bya1+l"z (elevation above sea level)" -BWS

#================ (d) size along z in .pos (bottom right)
gmt basemap -R0/1.15/$zmin/$zmax -JX4.3c/7c -X12.4c -Bxa0.5f0.25+l"element size" -Bya1 -BwSen+t"(d) Size along z in .pos"
box 0 1.15 $zup $zt | gmt plot -Gorange@40 -L
box 0 1.15 $zb $zdn | gmt plot -Gorange@40 -L
printf ">\n0 $zup\n1.15 $zup\n>\n0 $zdn\n1.15 $zdn\n" | gmt plot -W0.8p,blue,-
gmt plot tmp_pz.xy -W1.5p
printf ">\n0 0\n1.15 0\n" | gmt plot -W1.0p,navy,--
gmt text -F+f7p+j <<EOT
0.97 3.9 RM sizebo
0.55 2.05 LM upz in
0.55 0.68 LM downz in
0.45 1.75 LM sizein
0.11 1.35 LM A_obs
EOT
gmt text -F+f7p,navy+j <<EOT
0.55 -0.12 LT sea level
EOT
gmt text -F+f7p,darkorange3+j <<EOT
0.05 2.85 LB jump within one
0.05 2.63 LB z grid interval
EOT

#================ (a) plan view (top left)
gmt basemap -R-8/8/-8/8 -JX7.2c/7.2c -X-12.4c -Y8.8c -B+t"(a) Plan view (x-y)"
box -8 8 -8 8 | gmt plot -Ggray92
box -4 4 -4 4 | gmt plot -G198/224/252 -W1.5p,blue -L
gmt plot tmp_c_plan.xy -W0.8p,red,-
gmt plot tmp_c_src.xy -W0.6p,darkgreen,-
gmt plot tmp_src.xy -W2p,darkgreen
gmt plot tmp_src.xy -Sc0.15c -Gdarkgreen
echo "-2 2" | gmt plot -St0.3c -Gred -W0.5p
printf ">\n-8 2\n8 2\n" | gmt plot -W0.6p,black,.
gmt text -F+f7p+j <<EOT
0 6.6 CM sizebo at the outer boundary
0 5.6 CM (size increases from sizein to sizebo)
1.6 3.0 LM sizein
-2 2.5 CB site (A_obs)
-2 0.15 CT 3 sigma_obs
0.6 -2.75 CT source (A_src, 3 sigma_src,
0.6 -3.35 CT points every dlen_source)
6.0 2.3 CB section (c)
EOT
gmt text -N -F+f7p,blue+j <<EOT
4.1 4.0 LB north bound
4.1 -3.7 LB south bound
-4.0 -4.2 CT west bound
4.0 -4.2 CT east bound
EOT
echo "-4 -6.6 -8 -6.6" | gmt plot -Sv0.2c+s+e -W0.8p -Gblack
gmt text -F+f7p+j <<EOT
-6 -6.3 CB lenout
EOT
gmt text -N -F+f6.5p+j <<EOT
-8 -8.5 LT x = west bound - lenout
8 -8.5 RT x = -(west bound - lenout)
EOT

#================ (b) size along x (top right)
gmt basemap -R-8/8/0/1.15 -JX8.4c/4.5c -X9.0c -Y1.4c -Bxa4f2+l"x" -Bya0.5f0.25+l"element size" -BWSen+t"(b) Size along x through the site"
printf ">\n-4 0\n-4 1.15\n>\n4 0\n4 1.15\n" | gmt plot -W0.8p,blue,-
gmt plot tmp_px.xy -W1.5p
gmt text -F+f7p+j <<EOT
-7.6 0.55 LM sizebo
0.5 0.42 LM sizein
-1.6 0.10 LM A_obs
EOT
gmt text -F+f7p,blue+j <<EOT
-4 1.08 CM west bound
4 1.08 CM east bound
EOT
gmt end
rm -f tmp_*.xy gmt.history

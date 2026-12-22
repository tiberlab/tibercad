# This file is part of the tiberCAD module kpm.
#
# tiberCAD modules are licensed under the GNU General Public License v3.
#
# tiberCAD is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License,
# or (at your option) any later version.
#
# tiberCAD is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.
# Run from this directory after tibercad GaSbN.tib.
set terminal pngcairo size 1100,700
set output "dos.png"
set xlabel "Energy (eV)"
set ylabel "DOS (states/eV)"
set key top left
plot "output/kpm_dos.dat" using 1:2 with lines title "Jackson", \
     "" using 1:3 with lines title "Tetrahedron"
set output "spectral.png"
set xlabel "k-path distance (nm^{-1})"
set ylabel "Energy (eV)"
unset key
set view map
set pm3d map
splot "output/kpm_A(k,E).dat" using 1:2:3 with pm3d

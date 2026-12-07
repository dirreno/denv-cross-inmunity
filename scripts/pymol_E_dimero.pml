# Dimero "cabeza con cola" de la proteina E de DENV coloreado por dominio,
# con los sitios epitopicos de la distancia p-all-epitope resaltados.
#
# Uso, desde la raiz del repositorio:
#   "<entorno pymol>/python.exe" -m pymol -cq scripts/pymol_E_dimero.pml
#
# Hace falta PyMOL de codigo abierto: la version de Schrodinger sin licencia
# estampa "No License File - For Evaluation Only" sobre cada render.
#   conda create -n pymol -c conda-forge pymol-open-source
#
# Estructura: PDB 1OAN, cadenas A y B. El propio archivo declara que el
# ensamblaje biologico es dimerico y se obtiene con la operacion identidad,
# asi que las dos cadenas de la unidad asimetrica ya son el dimero: no hay
# que aplicar ninguna simetria.
#
# Vistas superior y lateral, como la figura 5 de Sarker et al. (2023). La
# orientacion sale de `orient`, que alinea el eje largo del dimero con la
# horizontal, y es por tanto aproximada: no deriva de la geometria del virion.
#
# Las imagenes salen con margen; ExtraFigures.ipynb las recorta despues.

reinitialize
load resources/structures/1OAN.cif, E
remove not polymer
remove not (chain A or chain B)
remove hydrogens

# Color pleno del dominio y version palida para lo que no es epitopo
set_color dom1,  [0.753, 0.224, 0.169]
set_color dom2,  [0.902, 0.761, 0.161]
set_color dom3,  [0.180, 0.435, 0.686]
set_color pale1, [0.937, 0.812, 0.800]
set_color pale2, [0.976, 0.941, 0.804]
set_color pale3, [0.816, 0.871, 0.929]

# ---- Dominios (Modis et al. 2004, Nature 427:313, fig. 1a, aplicados a las
# dos cadenas). No se usa la particion de CATH, que asigna la horquilla kl
# (270-279) al dominio I en vez de al II.
select dominioI,   E and resi 1-51+132-192+280-295
select dominioII,  E and resi 52-131+193-279
select dominioIII, E and resi 296-394

# ---- Sitios epitopicos de DistancesCalculation.ipynb
select epi_DI,   E and resi 47+123-126+148-165+167+170-177+180+279+293
select epi_DII,  E and resi 67-74+76-79+88+97-118+215+219+233+237+244-249+256+266-268+272-276
select epi_DIII, E and resi 282+298-311+314-370+372+382-385+387-390
select epitopos, epi_DI or epi_DII or epi_DIII

# ---- Ajustes de render
# PyMOL conserva el campo vertical al pedir un lienzo ancho, asi que un
# `ray` apaisado deja la molecula pequena. Se renderiza cuadrado y el recorte
# posterior se queda con la banda util.
bg_color white
set ray_opaque_background, 1
set antialias, 2
set ray_shadows, 0
set specular, 0.15
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 0
set depth_cue, 0
set orthoscopic, on

# ---- Cartoon por dominio. Las vistas de cinta van con la estructura opaca y
# sin marcar los epitopos: los sitios se ven en la vista de superficie.
hide everything
show cartoon, E
color dom1, dominioI
color dom2, dominioII
color dom3, dominioIII
set cartoon_transparency, 0.0, E
deselect

# ---- Vista superior
orient E
zoom E, buffer=2, complete=1
ray 2400, 2400
png figures/pymol_E_dimero_superior.png, dpi=300

# ---- Vista lateral
turn x, 90
zoom E, buffer=2, complete=1
ray 2400, 2400
png figures/pymol_E_dimero_lateral.png, dpi=300

# ---- Superficie en vista superior: es la cara que ve el anticuerpo. Los
# epitopos llevan el color pleno del dominio y el resto una version palida,
# de modo que lo saturado es exactamente lo epitopico.
turn x, -90
hide everything
show surface, E
set transparency, 0.0
set surface_quality, 1
# El tono sale SIEMPRE del dominio estructural, tanto en el palido como en el
# pleno. No se usa epi_DI/epi_DII/epi_DIII para colorear: esos son el grupo que
# les da DistancesCalculation.ipynb, que discrepa del dominio estructural en 6
# posiciones (123-126, 279, 282) y dejaba parches del color de otro dominio.
color pale1, dominioI
color pale2, dominioII
color pale3, dominioIII
color dom1, epitopos and dominioI
color dom2, epitopos and dominioII
color dom3, epitopos and dominioIII
zoom E, buffer=2, complete=1
ray 2400, 2400
png figures/pymol_E_dimero_superficie.png, dpi=300

save resources/structures/E_dimero_anotado.pse
print "Dimero listo: 3 imagenes en figures/ y la sesion en resources/structures/"

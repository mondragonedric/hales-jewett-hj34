# Cotas inferiores de Hales–Jewett HJ(3,r) por búsqueda local en el símplex

Autor: Edric Mondragon Herrera. Código y verificadores escritos con asistencia de Claude (Anthropic); la búsqueda se ejecutó en el equipo del autor.

## Resultado

| Certificado | Colores | n | Implica | Estado |
|---|---|---|---|---|
| `certificados/B_c3_n21.txt` | 3 | 21 | HJ(3,3) ≥ 22 | reproduce la cota publicada (Mouhib–Halbeisen, arXiv 2606.22155) |
| `certificados/A_c4_n50.txt` | 4 | 50 | HJ(3,4) ≥ 51 | reproduce la cota publicada (Mouhib, arXiv 2611.22205, sin revisión por pares) |
| `certificados/T4_c4_n51.txt` | 4 | 51 | HJ(3,4) ≥ 52 | **un paso por encima de la cota que el autor encontró en la literatura** |

**Alcance, dicho con precisión.** HJ(3,4) ≥ 52 es lo que implica un coloreo verificado de T₅₁. Hasta donde el autor buscó (dic. 2026, arXiv) no encontró una cota publicada mayor que 51; eso **no** demuestra que sea nueva. No se ha comparado con una revisión exhaustiva de la literatura ni ha sido revisada por pares. No se afirma ninguna cota superior ni que n=52 sea alcanzable.

## Método

Un coloreo simétrico de [3]^n depende solo del vector de conteos (a,b,c), a+b+c=n (el símplex Tₙ). Es libre de líneas combinatorias si y solo si ninguna "tripleta de esquina" {u+k·e₁, u+k·e₂, u+k·e₃} (1≤k≤n, u∈T_{n−k}) es monocromática (Lema 1 de Mouhib–Halbeisen). Un coloreo válido de Tₙ con r colores prueba HJ(3,r) ≥ n+1.

`src/hj35.c`: búsqueda tabú con pesos de restricciones; arranque en caliente copiando un Tₙ₋₁ válido y completando la cara libre, con extensión exacta de la cara por retroceso. `src/hj34.c`: versión anterior, más simple.

```
gcc -O3 -march=native -o hj35 src/hj35.c
./hj35 -c 4 -i certificados/A_c4_n50.txt -t 52 -m 40000 -r 7 -o salida
```
Opciones: `-c` colores, `-s` n inicial, `-t` n objetivo, `-m` segundos por n, `-r` semilla, `-i` coloreo inicial, `-o` prefijo, `-p K` tamaño de pool.

## Verificación

Formato: fila a (0..n) tiene n−a+1 dígitos; la posición b es el color de (a,b,n−a−b).

```
python verificacion/verify.py certificados/T4_c4_n51.txt --colores 4
python verificacion/verify_independiente.py certificados/T4_c4_n51.txt
```
- `verify.py`: revisa todas las tripletas de esquina; con `--brute` (n≤10) levanta el coloreo a [3]^n y revisa todas las líneas.
- `verify_independiente.py`: código aparte; revisa todas las tripletas y además muestrea 3 000 000 de líneas combinatorias directamente en [3]^n.

Resultado para T₅₁: 23 426 tripletas, 0 monocromáticas. Ambos verificadores y el buscador fueron escritos con la misma asistencia, así que la independencia es parcial; se invita a reimplementar el verificador. El lema se comprobó por fuerza bruta solo para n ≤ 10.

Huellas en `SHA256SUMS`.

## Límites y pendientes
- n=52 (HJ(3,4) ≥ 53) no se ha logrado. Los intentos de n=51 desde un solo arranque fallaron tras ~4 h; el éxito llegó con varios procesos en paralelo.
- Sin revisión por pares; pendiente que un tercero reproduzca el certificado.
- Pendiente: comparar con literatura más amplia antes de afirmar novedad.

## Referencias
- Mouhib, Halbeisen, arXiv:2606.22155.
- Mouhib, arXiv:2611.22205.
- Farnsworth, Conlon, Robertson, arXiv:2607.18111.

# libquadra

Biblioteca modular em **C11** voltada para **álgebra matricial**, **geometria analítica (cônicas e quádricas)** e **geração de malhas 3D**, com foco na visualização e análise de superfícies como o **hiperboloide de uma folha** e o **hiperboloide de duas folhas**.

---

## Principais funcionalidades

- **Álgebra Matricial (`mat`)**:
  - Operações com vetores `Vec3`, matrizes de transformação `Mat4` (rotação, translação, escala e inversa) e matrizes dinâmicas `MatN`.
  - Resolução de sistemas lineares $Ax = b$ via eliminação de Gauss com pivoteamento parcial.
- **Cônicas 2D (`conic`)**:
  - Classificação automática de curvas pelo discriminante $B^2 - 4AC$ (elipse, parábola, hipérbole e casos degenerados).
  - Amostragem de pontos para visualização.
- **Quádricas 3D (`quadric`)**:
  - Suporte a elipsoide, cone, paraboloide elíptico/hiperbólico, hiperboloide de uma folha e hiperboloide de duas folhas.
  - Avaliação implícita $F(x, y, z)$ considerando transformações rígidas no espaço.
  - Interseção de quádricas com planos $z = k$, retornando a seção cônica resultante.
- **Geração de Malhas 3D (`mesh`)**:
  - Tessalação paramétrica usando funções hiperbólicas ($\cosh$ e $\sinh$), tratando os dois ramos do hiperboloide de duas folhas de forma independente.
  - Exportação direta para arquivos `.obj` compatíveis com Blender, MeshLab e visualizadores 3D online.

---

## Estrutura do projeto

```text
libquadra/
├── include/
│   ├── mat.h        # Vetores, matrizes e resolução de sistemas lineares
│   ├── conic.h      # Classificação e amostragem de cônicas 2D
│   ├── quadric.h    # Quádricas 3D, transformações e cortes planos
│   └── mesh.h       # Geração de malhas triangulares e exportação .obj
├── src/
│   ├── mat.c
│   ├── conic.c
│   ├── quadric.c
│   └── mesh.c
├── examples/
│   └── demo.c       # Exemplo completo gerando sistemas, cortes e arquivos .obj
├── Makefile
└── README.md

# Clonar o repositório
git clone [https://github.com/SEU-USUARIO/libquadra.git](https://github.com/SEU-USUARIO/libquadra.git)
cd libquadra

# Compilar a biblioteca e o exemplo
make

# Executar a demonstração
./bin/demo

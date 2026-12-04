# libquadra

**Biblioteca modular em C11 para álgebra matricial, geometria analítica e geração de malhas tridimensionais.**

<p align="center">
  <strong>Mathematics · Computational Geometry · 3D Mesh Generation</strong>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Language-C11-blue?style=for-the-badge&logo=c" alt="C11">
  <img src="https://img.shields.io/badge/Build-Makefile-orange?style=for-the-badge&logo=gnu" alt="Makefile">
  <img src="https://img.shields.io/badge/Format-Wavefront%20OBJ-green?style=for-the-badge" alt="OBJ">
  <img src="https://img.shields.io/badge/License-MIT-lightgrey?style=for-the-badge" alt="MIT">
</p>

---

## Sobre o projeto

A **libquadra** é uma biblioteca modular desenvolvida em **C11**, projetada para implementar operações matemáticas e geométricas aplicadas à computação científica e à visualização tridimensional.

O projeto integra ferramentas de álgebra linear, classificação de cônicas, análise de superfícies quádricas e geração de malhas poligonais, permitindo trabalhar com representações matemáticas de objetos geométricos e suas respectivas visualizações.

Um dos principais objetivos é oferecer suporte à construção e análise de superfícies como elipsoides, cones, paraboloides e hiperboloides, incluindo suas interseções com planos e exportação para formatos utilizados em ferramentas de modelagem 3D.

## Funcionalidades

### 1. Álgebra Matricial — `mat`

Módulo responsável pelas operações de álgebra linear e transformações geométricas.

- Estruturas vetoriais `Vec3`.
- Matrizes de transformação homogênea `Mat4`.
- Operações de rotação, translação e escala.
- Cálculo de matrizes inversas.
- Matrizes dinâmicas `MatN`.
- Resolução de sistemas lineares \(Ax=b\).
- Eliminação de Gauss com pivoteamento parcial.

### 2. Geometria Analítica 2D — `conic`

Implementa operações sobre curvas cônicas representadas por equações de segundo grau:

\[
Ax^2+Bxy+Cy^2+Dx+Ey+F=0
\]

Funcionalidades:

- Classificação automática de cônicas.
- Identificação de elipses, parábolas e hipérboles.
- Identificação de casos degenerados.
- Análise do discriminante:

\[
\Delta=B^2-4AC
\]

- Amostragem de pontos para representação gráfica das curvas.

### 3. Superfícies Quádricas — `quadric`

Módulo dedicado à representação e análise de superfícies tridimensionais de segundo grau.

Superfícies suportadas:

| Superfície | Representação |
|---|---|
| Elipsoide | \(x^2/a^2+y^2/b^2+z^2/c^2=1\) |
| Cone elíptico | \(x^2/a^2+y^2/b^2-z^2/c^2=0\) |
| Paraboloide elíptico | \(x^2/a^2+y^2/b^2=z\) |
| Paraboloide hiperbólico | \(x^2/a^2-y^2/b^2=z\) |
| Hiperboloide de uma folha | \(x^2/a^2+y^2/b^2-z^2/c^2=1\) |
| Hiperboloide de duas folhas | \(z^2/c^2-x^2/a^2-y^2/b^2=1\) |

Outros recursos:

- Avaliação implícita de superfícies por \(F(x,y,z)\).
- Aplicação de transformações rígidas no espaço.
- Interseção de quádricas com planos \(z=k\).
- Retorno das seções cônicas resultantes dos cortes.

### 4. Geração de Malhas 3D — `mesh`

Módulo responsável pela discretização de superfícies matemáticas em estruturas poligonais.

Recursos:

- Tesselação paramétrica de superfícies.
- Utilização de funções hiperbólicas `cosh()` e `sinh()`.
- Tratamento independente dos dois ramos do hiperboloide de duas folhas.
- Construção de malhas triangulares.
- Exportação de modelos no formato Wavefront `.obj`.

Os modelos exportados podem ser visualizados e manipulados em ferramentas como:

- Blender
- MeshLab
- Visualizadores 3D compatíveis com Wavefront OBJ

---

## Estrutura do projeto

```text
libquadra/
│
├── include/
│   ├── mat.h
│   ├── conic.h
│   ├── quadric.h
│   └── mesh.h
│
├── src/
│   ├── mat.c
│   ├── conic.c
│   ├── quadric.c
│   └── mesh.c
│
├── examples/
│   └── demo.c
│
├── bin/
│
├── Makefile
└── README.md
```

| Diretório/arquivo | Responsabilidade |
|---|---|
| `include/` | Interfaces públicas dos módulos |
| `src/` | Implementações das funcionalidades |
| `examples/` | Exemplos de utilização |
| `bin/` | Executáveis gerados durante a compilação |
| `Makefile` | Automação do processo de compilação |
| `README.md` | Documentação do projeto |

## Instalação e compilação

### Pré-requisitos

- GCC ou compilador compatível com C11.
- GNU Make.
- Biblioteca matemática padrão (`libm`).

### 1. Clonar o repositório

```bash
git clone https://github.com/SEU-USUARIO/libquadra.git

cd libquadra
```

### 2. Compilar

```bash
make
```

### 3. Executar a demonstração

```bash
./bin/demo
```

A demonstração apresenta exemplos de utilização dos módulos matemáticos e geométricos, incluindo operações matriciais, análise de superfícies e geração de arquivos tridimensionais.

## Exemplo de aplicação

Um dos principais casos de utilização da biblioteca é a geração de um hiperboloide de uma folha.

Sua equação canônica é:

\[
\frac{x^2}{a^2}+
\frac{y^2}{b^2}-
\frac{z^2}{c^2}=1
\]

Uma parametrização possível para a superfície é:

\[
x(u,v)=a\cosh(v)\cos(u)
\]

\[
y(u,v)=b\cosh(v)\sin(u)
\]

\[
z(u,v)=c\sinh(v)
\]

Onde:

- \(u\) representa o parâmetro angular.
- \(v\) representa o parâmetro hiperbólico.
- \(a\), \(b\) e \(c\) controlam as dimensões da superfície.

A discretização desses parâmetros permite construir uma malha triangular que representa computacionalmente a superfície.

## Aplicações

A libquadra pode ser utilizada em diferentes contextos:

- Computação gráfica e modelagem geométrica.
- Visualização de superfícies matemáticas.
- Ensino de álgebra linear e geometria analítica.
- Simulação e análise de objetos tridimensionais.
- Desenvolvimento de ferramentas de computação científica.
- Estudos de geometria computacional.

## Tecnologias utilizadas

- **C11:** implementação da biblioteca.
- **GCC:** compilação do código.
- **GNU Make:** automação da compilação.
- **Wavefront OBJ:** intercâmbio de modelos tridimensionais.
- **Blender / MeshLab:** visualização e inspeção das malhas.

## Objetivos de desenvolvimento

- [x] Estrutura modular da biblioteca.
- [x] Implementação dos módulos matemáticos.
- [x] Classificação de cônicas.
- [x] Representação de superfícies quádricas.
- [x] Geração paramétrica de malhas.
- [x] Exportação de modelos OBJ.
- [ ] Expansão dos testes automatizados.
- [ ] Documentação completa da API.
- [ ] Novos métodos de análise geométrica.

## Contribuição

Contribuições são bem-vindas!

1. Faça um fork do projeto.
2. Crie uma branch para sua implementação.
3. Desenvolva e teste suas alterações.
4. Envie um Pull Request descrevendo as modificações.

## Licença

Este projeto está licenciado sob a licença MIT. Consulte o arquivo `LICENSE` para obter mais informações.

---

<p align="center">
  Desenvolvido em C11 com foco em matemática computacional, geometria e computação gráfica.
</p>

<p align="center">
  <strong>libquadra — Mathematical structures into computational geometry.</strong>
</p>

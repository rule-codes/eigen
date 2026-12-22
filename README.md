# eigen

Use this package for the lowest eigenpairs of a large sparse symmetric pencil A x = λ B x with B positive definite: the squared angular frequencies and mode shapes of a structure from its stiffness and mass matrices.

Class: atom.

Licence: AGPL 3.0 only, or the [commercial licence](https://rule.codes/licence), from €1,000 a year.

## Install

- `.package(url: "https://github.com/rule-codes/eigen", branch: "main")`
- `.product(name: "Eigen", package: "eigen")`
- `.product(name: "Eigen Test Support", package: "eigen")`

## Products

- `Eigen` (library)
- `Eigen Test Support` (library)

## Platforms

- macOS 27
- iOS 27
- tvOS 27
- watchOS 27
- visionOS 27

## Interface

### Eigen

- `Eigen` (enum)
- `Eigen.Error` (enum)
- `Eigen.Pair` (struct)
- `Eigen.Pencil` (struct)
- `Eigen.Pencil.Options` (struct)
- `Eigen.Tridiagonal` (struct)

### Eigen_Test_Support

- `Eigen.Pencil.Ends` (enum)

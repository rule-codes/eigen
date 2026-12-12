#if (os(macOS) || os(Linux)) && !DEBUG
    import Benchmark
    import Eigen
    import Testing

    extension Allocations {
        static func tridiagonal() throws(Eigen.Error) -> Eigen.Tridiagonal<Double> {
            try Eigen.Tridiagonal<Double>(diagonal: [2, 2, 2, 2], subdiagonal: [-1, -1, -1])
        }

        static func matrices() throws(Sparse.Error) -> (stiffness: Sparse.Symmetric<Double>, mass: Sparse.Symmetric<Double>) {
            let stiffness = try Sparse.Symmetric<Double>(
                order: 3,
                entries: [
                    .init(Ordinal(0), Ordinal(0), 2), .init(Ordinal(1), Ordinal(1), 2), .init(Ordinal(2), Ordinal(2), 2),
                    .init(Ordinal(0), Ordinal(1), -1), .init(Ordinal(1), Ordinal(2), -1),
                ]
            )
            let mass = try Sparse.Symmetric<Double>(
                order: 3,
                entries: [.init(Ordinal(0), Ordinal(0), 1), .init(Ordinal(1), Ordinal(1), 1), .init(Ordinal(2), Ordinal(2), 1)]
            )
            return (stiffness, mass)
        }

        @Test
        func `Eigen.Pencil.init(_:_:)`() throws(Sparse.Error) {
            let matrices = try Self.matrices()
            Self.record("Eigen.Pencil.init(_:_:)", expected: 0) {
                Benchmark.consume(Result { () throws(Eigen.Error) in try Eigen.Pencil(matrices.stiffness, matrices.mass) })
            }
        }

        @Test
        func `Eigen.Pencil.lowest(_:options:)`() throws {
            let matrices = try Self.matrices()
            let pencil = try Eigen.Pencil(matrices.stiffness, matrices.mass)
            // CEILING: The Lanczos solver factors the shifted pencil and keeps its basis, its Ritz values and each
            //   vector it returns; for two modes of this pencil of order three that is 116 allocations.
            Self.record("Eigen.Pencil.lowest(_:options:)", expected: 116) {
                Benchmark.consume(Result { () throws(Eigen.Error) in try pencil.lowest(2) })
            }
        }

        @Test
        func `Eigen.Tridiagonal.values`() throws(Eigen.Error) {
            let tridiagonal = try Self.tridiagonal()
            // CEILING: The iteration works on a copy of the diagonal, which it returns, and one of the subdiagonal.
            Self.record("Eigen.Tridiagonal.values", expected: 2) { Benchmark.consume(tridiagonal.values) }
        }

        @Test
        func `Eigen.Tridiagonal.pairs`() throws(Eigen.Error) {
            let tridiagonal = try Self.tridiagonal()
            // CEILING: The iteration works on the diagonal, the subdiagonal and the vectors; the result is one array
            //   of pairs and one vector per pair, so 3 + 1 + 4 for this order of four.
            Self.record("Eigen.Tridiagonal.pairs", expected: 8) { Benchmark.consume(tridiagonal.pairs) }
        }
    }
#endif

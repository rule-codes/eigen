import Eigen
import Eigen_Test_Support
import Foundation
import Sparse_Test_Support
import Testing

enum `Eigen Tests` {}

extension `Eigen Tests` {
    static func relative(_ a: [Double], _ b: [Double]) -> Double {
        precondition(a.count == b.count)
        return zip(a, b).reduce(0) { Swift.max($0, Swift.abs($1.0 - $1.1) / Swift.max(Swift.abs($1.1), 1e-300)) }
    }

    static func string(points: Int) -> [Double] {
        let h = 1 / Double(points + 1)
        return (1...points).map { p in
            let c = cos(Double(p) * Double.pi * h)
            return 6 / (h * h) * (1 - c) / (2 + c)
        }.sorted()
    }

    static func plate(rows: Int, columns: Int, spacing h: Double) -> [Double] {
        func mu(_ p: Int, _ n: Int) -> Double {
            let s = sin(Double(p) * Double.pi / Double(2 * (n + 1)))
            return 4 * s * s / (h * h)
        }
        var values: [Double] = []
        var p = 1
        while p <= columns {
            var q = 1
            while q <= rows {
                let sum = mu(p, columns) + mu(q, rows)
                values.append(sum * sum)
                q += 1
            }
            p += 1
        }
        return values.sorted()
    }

    static func dense(_ a: [[Double]], _ b: [[Double]]) -> [Double] {
        let n = a.count
        var l = [[Double]](repeating: [Double](repeating: 0, count: n), count: n)
        var i = 0
        while i < n {
            var j = 0
            while j <= i {
                var sum = b[i][j]
                var k = 0
                while k < j {
                    sum -= l[i][k] * l[j][k]
                    k += 1
                }
                l[i][j] = i == j ? sum.squareRoot() : sum / l[j][j]
                j += 1
            }
            i += 1
        }
        var y = a
        var column = 0
        while column < n {
            var i = 0
            while i < n {
                var sum = y[i][column]
                var k = 0
                while k < i {
                    sum -= l[i][k] * y[k][column]
                    k += 1
                }
                y[i][column] = sum / l[i][i]
                i += 1
            }
            column += 1
        }
        var c = y
        var row = 0
        while row < n {
            var i = 0
            while i < n {
                var sum = y[row][i]
                var k = 0
                while k < i {
                    sum -= l[i][k] * c[row][k]
                    k += 1
                }
                c[row][i] = sum / l[i][i]
                i += 1
            }
            row += 1
        }
        var sweep = 0
        while sweep < 100 {
            var off = 0.0
            var i = 0
            while i < n {
                off += c[i].enumerated().filter { $0.offset != i }.reduce(0) { $0 + $1.element * $1.element }
                i += 1
            }
            if off < 1e-28 { break }
            var p = 0
            while p < n {
                var q = p + 1
                while q < n {
                    defer { q += 1 }
                    if c[p][q] == 0 { continue }
                    let theta = (c[q][q] - c[p][p]) / (2 * c[p][q])
                    let t = (theta >= 0 ? 1 : -1) / (Swift.abs(theta) + (theta * theta + 1).squareRoot())
                    let cs = 1 / (t * t + 1).squareRoot()
                    let sn = t * cs
                    var k = 0
                    while k < n {
                        let ckp = c[k][p]
                        let ckq = c[k][q]
                        c[k][p] = cs * ckp - sn * ckq
                        c[k][q] = sn * ckp + cs * ckq
                        k += 1
                    }
                    k = 0
                    while k < n {
                        let cpk = c[p][k]
                        let cqk = c[q][k]
                        c[p][k] = cs * cpk - sn * cqk
                        c[q][k] = sn * cpk + cs * cqk
                        k += 1
                    }
                }
                p += 1
            }
            sweep += 1
        }
        return (0..<n).map { c[$0][$0] }.sorted()
    }
}

extension `Eigen Tests` {
    static func pencil(_ diagonal: [Double], mass: [Double]? = nil) throws -> Eigen.Pencil<Double> {
        func matrix(_ values: [Double]) throws -> Sparse.Symmetric<Double> {
            try .init(
                order: Cardinal(UInt(values.count)),
                entries: values.enumerated().map { .init(Ordinal(UInt($0.offset)), Ordinal(UInt($0.offset)), $0.element) }
            )
        }
        return try Eigen.Pencil(matrix(diagonal), matrix(mass ?? diagonal.map { _ in 1 }))
    }

    static func isClose(_ a: [Double], _ b: [Double], _ tolerance: Double) -> Bool {
        a.count == b.count && zip(a, b).allSatisfy { Swift.abs($0 - $1) <= tolerance * Swift.max(1, Swift.abs($1)) }
    }
}

extension `Eigen Tests` {
    @Suite
    struct Diagonal {
        @Test(
            arguments: [
                [1, 1, 1, 1], [-3, -1, 2], [0, 1, 2], [2, 4, -3, 2, -1], [-2, 2, 4, -3, 1, -1, 2], [1, 1 + 1e-9, 1 + 2e-9, 5, 6],
                [4, 2, 2, 0, 1, 4],
            ] as [[Double]]
        )
        func `Every eigenvalue is found as often as it stands on the diagonal`(diagonal: [Double]) throws {
            let pencil = try `Eigen Tests`.pencil(diagonal)
            for seed in UInt64(0)..<8 {
                let pairs = try pencil.lowest(Cardinal(UInt(diagonal.count)), options: .init(seed: seed))
                #expect(`Eigen Tests`.isClose(pairs.map(\.value), diagonal.sorted(), 1e-12))
                #expect(try pencil.orthogonality(of: pairs) < 1e-12)
            }
        }

        @Test(arguments: [1, 1.5, 2, 5, -4] as [Double])
        func `A given shift, on an eigenvalue or above some, loses none`(shift: Double) throws {
            let pairs = try `Eigen Tests`.pencil([1, 2]).lowest(2, options: .init(shift: shift))
            #expect(`Eigen Tests`.isClose(pairs.map(\.value), [1, 2], 1e-12))
        }

        @Test
        func `A shift given as the lowest eigenvalue itself still finds it`() throws {
            for step in 0..<20 {
                let coupling = -1 - Double(step) / 977
                let last = 3 + Double((7 + step) % 11) / 7
                let first = 3 + Double(step % 11) / 7
                let pencil = try Eigen.Pencil<Double>(
                    .init(order: 2, entries: [.init(0, 0, first), .init(1, 1, last), .init(0, 1, coupling)]),
                    .init(order: 2, entries: [.init(0, 0, 2), .init(1, 1, 2), .init(0, 1, 0.3)])
                )
                let lowest = try pencil.lowest(1)
                let again = try pencil.lowest(1, options: .init(shift: lowest[0].value))
                #expect(`Eigen Tests`.isClose(again.map(\.value), lowest.map(\.value), 1e-14))
            }
        }

        @Test
        func `A shift that is no number, or too far above the lowest eigenvalue to reach it, is refused`() throws {
            #expect(throws: Eigen.Error.shift) { try `Eigen Tests`.pencil([1, 2]).lowest(1, options: .init(shift: .nan)) }
            #expect(throws: Eigen.Error.shift) {
                try `Eigen Tests`.pencil([1, -1], mass: [1, 1e-300]).lowest(1, options: .init(shift: 0))
            }
        }

        @Test
        func `A count past the order is refused, however large, and a count of zero asks nothing of the pencil`() throws {
            let pencil = try `Eigen Tests`.pencil([1, 2])
            for count: Cardinal in [3, Cardinal(UInt(Int.max)), Cardinal(UInt(Int.max) + 1), .max] {
                #expect(throws: Eigen.Error.count) { try pencil.lowest(count) }
            }
            let indefinite = try `Eigen Tests`.pencil([1, 2], mass: [-1, 0])
            #expect(try indefinite.lowest(0).isEmpty)
            #expect(throws: Eigen.Error.shift) { try `Eigen Tests`.pencil([1, 2], mass: [1, 0]).lowest(1) }
        }

        @Test
        func `A basis larger than the order is the order, however large`() throws {
            let line = (1...12).map(Double.init)
            let pencil = try `Eigen Tests`.pencil(line)
            let expected = try pencil.lowest(12, options: .init(basis: 12))
            #expect(`Eigen Tests`.isClose(expected.map(\.value), line, 1e-12))
            for basis: Cardinal in [13, Cardinal(UInt(Int.max) + 1), .max] {
                #expect(try pencil.lowest(12, options: .init(basis: basis)) == expected)
            }
        }

        @Test
        func `Pairs at a loose tolerance and a small basis meet that tolerance, or the solver says incomplete`() throws {
            let diagonals: [[Double]] = [
                [-1, 3, 0, 1, -1, 2, 3], [3, 1, 2, 3, 2], [-1, 4, 3, 4, 2, 2], [-3, 2, -1, -1, 3, -2, 0, 4], [-1, 0, 0, -1, -1, -3],
                [4, 1, -2, -1, 2, -1, 2], [0, -3, 1, 3, 1, 1], [-3, -3, 4, 1, -2, 2], [2, 3, 1, 2, 2], [0, -2, 0, -3],
            ]
            var solved = 0
            var refused = 0
            for diagonal in diagonals {
                let pencil = try `Eigen Tests`.pencil(diagonal)
                for tolerance in [0.5, 0.2, 0.1, 0.03, 1e-12] {
                    for basis: Cardinal in [1, 2, 3] {
                        for seed in UInt64(0)..<4 {
                            let pairs: [Eigen.Pair<Double>]
                            do throws(Eigen.Error) {
                                pairs = try pencil.lowest(3, options: .init(tolerance: tolerance, basis: basis, seed: seed))
                            } catch {
                                refused += 1
                                #expect(error == .incomplete)
                                continue
                            }
                            solved += 1
                            #expect(pairs.count == 3)
                            #expect(try pencil.residual(of: pairs) <= tolerance * 1.01)
                        }
                    }
                }
            }
            #expect(solved > 100)
            #expect(refused > 100)
        }
    }
}

extension `Eigen Tests` {
    @Suite
    struct Tridiagonal {
        @Test
        func `The eigenvalues of tridiag(−1, 2, −1) are 2 − 2cos(pπ/(n+1))`() throws {
            let n = 60
            let matrix = try Eigen.Tridiagonal(
                diagonal: [Double](repeating: 2, count: n),
                subdiagonal: [Double](repeating: -1, count: n - 1)
            )
            let expected = (1...n).map { 2 - 2 * cos(Double($0) * Double.pi / Double(n + 1)) }.sorted()
            #expect(zip(matrix.values, expected).allSatisfy { Swift.abs($0 - $1) < 1e-13 })
        }

        @Test
        func `The pairs are orthonormal eigenpairs`() throws {
            let diagonal = (0..<25).map { Double(($0 * 37) % 11) - 5 }
            let subdiagonal = (0..<24).map { Double(($0 * 13) % 7) - 3 }
            let matrix = try Eigen.Tridiagonal(diagonal: diagonal, subdiagonal: subdiagonal)
            let pairs = matrix.pairs
            for pair in pairs {
                var row = 0
                while row < 25 {
                    var product = diagonal[row] * pair.vector[row]
                    if row > 0 { product += subdiagonal[row - 1] * pair.vector[row - 1] }
                    if row < 24 { product += subdiagonal[row] * pair.vector[row + 1] }
                    #expect(Swift.abs(product - pair.value * pair.vector[row]) < 1e-12)
                    row += 1
                }
            }
            var i = 0
            while i < 25 {
                var j = 0
                while j < 25 {
                    let dot = zip(pairs[i].vector, pairs[j].vector).reduce(0) { $0 + $1.0 * $1.1 }
                    #expect(Swift.abs(dot - (i == j ? 1 : 0)) < 1e-12)
                    j += 1
                }
                i += 1
            }
            #expect(pairs.map(\.value) == matrix.values)
        }

        @Test
        func `Couplings whose products underflow split the matrix and leave the large eigenvalues`() throws {
            let tiny = Double.leastNonzeroMagnitude
            let matrix = try Eigen.Tridiagonal(diagonal: [1e-300, tiny, tiny, tiny], subdiagonal: [1e-200, tiny, -1])
            #expect(zip(matrix.values, [-1, 0, 0, 1]).allSatisfy { Swift.abs($0 - $1) < 1e-15 })
            for pair in matrix.pairs {
                #expect(Swift.abs(pair.vector.reduce(0) { $0 + $1 * $1 } - 1) < 1e-15)
            }
        }

        @Test
        func `An entry that is no number ends in eigenvalues that are no numbers`() throws {
            let matrix = try Eigen.Tridiagonal(diagonal: [1, .nan, 2], subdiagonal: [1, 1])
            #expect(matrix.values.count == 3)
            #expect(matrix.values.allSatisfy { $0.isNaN })
        }

        @Test
        func `A matrix without couplings gives its diagonal ascending with unit vectors, and an empty one nothing`() throws {
            let pairs = try Eigen.Tridiagonal<Double>(diagonal: [3, 1, 2], subdiagonal: [0, 0]).pairs
            #expect(pairs == [.init(value: 1, vector: [0, 1, 0]), .init(value: 2, vector: [0, 0, 1]), .init(value: 3, vector: [1, 0, 0])])
            let empty = try Eigen.Tridiagonal<Double>(diagonal: [], subdiagonal: [])
            #expect(empty.pairs.isEmpty)
        }

        @Test
        func `A diagonal of the wrong length is refused`() throws {
            #expect(throws: Eigen.Error.order) { try Eigen.Tridiagonal<Double>(diagonal: [1, 2], subdiagonal: []) }
        }
    }

    @Suite
    struct String {
        @Test
        func `A string of one point, and of none, has as many modes`() throws {
            let single = try Eigen.Pencil<Double>.string(points: 1).lowest(1)
            #expect(`Eigen Tests`.isClose(single.map(\.value), [12], 1e-12))
            for ends in [Eigen.Pencil<Double>.Ends.fixed, .free] {
                let pencil = try Eigen.Pencil<Double>.string(points: 0, ends: ends)
                #expect(pencil.a.order == 0)
                #expect(try pencil.lowest(0).isEmpty)
            }
        }

        @Test
        func `A fixed string's modes match the discrete closed form`() throws {
            let pencil = try Eigen.Pencil<Double>.string(points: 400)
            let pairs = try pencil.lowest(30)
            #expect(`Eigen Tests`.relative(pairs.map(\.value), Array(`Eigen Tests`.string(points: 400).prefix(30))) < 1e-10)
            #expect(try pencil.residual(of: pairs) < 1e-10)
            #expect(try pencil.orthogonality(of: pairs) < 1e-10)
        }

        @Test
        func `A fixed string's lowest modes approach (pπ)²`() throws {
            let pairs = try Eigen.Pencil<Double>.string(points: 400).lowest(5)
            for (index, pair) in pairs.enumerated() {
                let p = Double(index + 1)
                let h = 1.0 / 401
                #expect(Swift.abs(pair.value / (p * p * Double.pi * Double.pi) - 1) < pow(p * Double.pi * h, 2) / 10)
            }
        }

        @Test
        func `A free string has a rigid mode at zero and the rest in closed form`() throws {
            let points = 300
            let pencil = try Eigen.Pencil<Double>.string(points: Cardinal(UInt(points)), ends: .free)
            let pairs = try pencil.lowest(12)
            let h = 1 / Double(points - 1)
            let expected = (0..<12).map { p in
                let c = cos(Double(p) * Double.pi / Double(points - 1))
                return 6 / (h * h) * (1 - c) / (2 + c)
            }
            #expect(Swift.abs(pairs[0].value) < 1e-8)
            #expect(`Eigen Tests`.relative(pairs.dropFirst().map(\.value), Array(expected.dropFirst())) < 1e-10)
            #expect(try pencil.residual(of: pairs) < 1e-10)
            #expect(try pencil.orthogonality(of: pairs) < 1e-10)
        }

        @Test
        func `Many modes are found over many shifts and none is skipped`() throws {
            let pencil = try Eigen.Pencil<Double>.string(points: 600)
            let pairs = try pencil.lowest(150, options: .init(basis: 50))
            #expect(`Eigen Tests`.relative(pairs.map(\.value), Array(`Eigen Tests`.string(points: 600).prefix(150))) < 1e-9)
            #expect(try pencil.residual(of: pairs) < 1e-10)
            #expect(try pencil.orthogonality(of: pairs) < 1e-9)
        }
    }

    @Suite
    struct Plate {
        @Test
        func `A square plate's modes, repeated ones included, match the discrete closed form`() throws {
            let side = 30
            let h = 1 / Double(side + 1)
            let pencil = try Eigen.Pencil<Double>.plate(rows: Cardinal(UInt(side)), columns: Cardinal(UInt(side)), spacing: h)
            let pairs = try pencil.lowest(60)
            let expected = Array(`Eigen Tests`.plate(rows: side, columns: side, spacing: h).prefix(60))
            #expect(`Eigen Tests`.relative(pairs.map(\.value), expected) < 1e-9)
            #expect(try pencil.residual(of: pairs) < 1e-10)
            #expect(try pencil.orthogonality(of: pairs) < 1e-10)
        }

        @Test(arguments: [40, 60, 100] as [Cardinal])
        func `The lowest modes of a plate do not depend on the size of the basis`(basis: Cardinal) throws {
            let pencil = try Eigen.Pencil<Double>.plate(rows: 12, columns: 12, spacing: 1.0 / 13)
            let expected = Array(`Eigen Tests`.plate(rows: 12, columns: 12, spacing: 1.0 / 13).prefix(40))
            for seed in UInt64(0)..<4 {
                let pairs = try pencil.lowest(40, options: .init(basis: basis, seed: seed))
                #expect(`Eigen Tests`.relative(pairs.map(\.value), expected) < 1e-9)
                #expect(try pencil.orthogonality(of: pairs) < 1e-9)
            }
        }

        @Test
        func `Every mode of a plate is found`() throws {
            let pencil = try Eigen.Pencil<Double>.plate(rows: 12, columns: 12, spacing: 1.0 / 13)
            let pairs = try pencil.lowest(144)
            #expect(`Eigen Tests`.relative(pairs.map(\.value), `Eigen Tests`.plate(rows: 12, columns: 12, spacing: 1.0 / 13)) < 1e-9)
            #expect(try pencil.orthogonality(of: pairs) < 1e-10)
        }

        @Test
        func `A rectangular plate's lowest modes approach π⁴((p/a)² + (q/b)²)²`() throws {
            let h = 1.0 / 40
            let pencil = try Eigen.Pencil<Double>.plate(rows: 39, columns: 59, spacing: h)
            let pairs = try pencil.lowest(4)
            let pi4 = pow(Double.pi, 4)
            let continuum = [(1, 1), (2, 1), (3, 1), (1, 2)].map { p, q in
                let s = pow(Double(p) / 1.5, 2) + pow(Double(q), 2)
                return pi4 * s * s
            }.sorted()
            #expect(`Eigen Tests`.relative(pairs.map(\.value), continuum) < 5e-3)
        }
    }

    @Suite
    struct Pencils {
        @Test(arguments: [1, 2, 3])
        func `Every eigenvalue of a scattered pencil matches a dense solve`(seed: UInt64) throws {
            let order: Cardinal = 40
            let a = try Sparse.Symmetric<Double>.scattered(order: order, perRow: 3, seed: seed)
                .adding(try .tridiagonal(order: order, diagonal: 1, subdiagonal: 0), scaledBy: -3)
            let b = try Sparse.Symmetric<Double>.scattered(order: order, perRow: 2, seed: seed + 10)
            let pencil = try Eigen.Pencil(a, b)
            let pairs = try pencil.lowest(order)
            let expected = `Eigen Tests`.dense(a.dense, b.dense)
            #expect(expected[0] < 0)
            #expect(zip(pairs.map(\.value), expected).allSatisfy { Swift.abs($0 - $1) < 1e-9 * Swift.max(1, Swift.abs($1)) })
            #expect(try pencil.residual(of: pairs) < 1e-10)
            #expect(try pencil.orthogonality(of: pairs) < 1e-9)
        }

        @Test
        func `The lowest k values come ascending, one vector each, and the inertia counts k below the next`() throws {
            let pencil = try Eigen.Pencil<Double>.string(points: 200)
            let pairs = try pencil.lowest(21)
            let lowest = Array(pairs.prefix(20))
            #expect(lowest.count == 20)
            #expect(zip(lowest, lowest.dropFirst()).allSatisfy { $0.value <= $1.value })
            #expect(lowest.allSatisfy { $0.vector.count == 200 })
            let shift = (pairs[19].value + pairs[20].value) / 2
            let factorization = try pencil.a.adding(pencil.b, scaledBy: -shift).factorization()
            #expect(factorization.inertia.negative == 20)
        }

        @Test
        func `A solver that cannot verify the count fails with incomplete`() throws {
            let pencil = try Eigen.Pencil<Double>.string(points: 50)
            #expect(throws: Eigen.Error.incomplete) { try pencil.lowest(3, options: .init(tolerance: 0)) }
        }

        @Test
        func `Every pair meets the residual bound at the default tolerance`() throws {
            let tolerance = Eigen.Pencil<Double>.Options().tolerance
            let string = try Eigen.Pencil<Double>.string(points: 300)
            #expect(try string.residual(of: try string.lowest(20)) <= tolerance)
            let plate = try Eigen.Pencil<Double>.plate(rows: 20, columns: 20, spacing: 1.0 / 21)
            #expect(try plate.residual(of: try plate.lowest(20)) <= tolerance)
        }

        @Test
        func `The default tolerance is ε to the power three quarters, about 1.8e-12 for Double`() {
            let tolerance = Eigen.Pencil<Double>.Options().tolerance
            #expect(Swift.abs(tolerance / pow(Double.ulpOfOne, 0.75) - 1) < 1e-12)
            #expect(Swift.abs(tolerance - 1.8e-12) < 0.05e-12)
        }

        @Test
        func `The same pencil, options and seed give the same pairs`() throws {
            let pencil = try Eigen.Pencil<Double>.plate(rows: 15, columns: 15, spacing: 1.0 / 16)
            let options = Eigen.Pencil<Double>.Options(seed: 7)
            #expect(try pencil.lowest(12, options: options) == pencil.lowest(12, options: options))
        }

        @Test
        func `Bad questions are refused`() throws {
            let pencil = try Eigen.Pencil<Double>.string(points: 5)
            #expect(throws: Eigen.Error.count) { try pencil.lowest(6) }
            #expect(try pencil.lowest(0).isEmpty)
            #expect(throws: Eigen.Error.order) {
                try Eigen.Pencil(try Sparse.Symmetric<Double>.laplacian(rows: 2, columns: 2), try .laplacian(rows: 1, columns: 2))
            }
            #expect(throws: Eigen.Error.shift) {
                try Eigen.Pencil(try Sparse.Symmetric<Double>.laplacian(rows: 2, columns: 2), try .laplacian(rows: 2, columns: 2).scaled(by: -1))
                    .lowest(1)
            }
        }
    }
}

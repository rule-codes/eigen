// swift-tools-version: 6.4
import PackageDescription

let package = Package(
    name: "eigen",
    platforms: [.macOS(.v27), .iOS(.v27), .tvOS(.v27), .watchOS(.v27), .visionOS(.v27)],
    products: [
        .library(name: "Eigen", targets: ["Eigen"]),
        .library(name: "Eigen Test Support", targets: ["Eigen Test Support"]),
    ],
    dependencies: [
        .package(url: "https://github.com/rule-codes/cardinal", branch: "main"),
        .package(url: "https://github.com/rule-codes/sparse", branch: "main"),
        .package(url: "https://github.com/rule-codes/threefry", branch: "main"),
    ],
    targets: [
        .target(
            name: "Eigen",
            dependencies: [
                .product(name: "Cardinal", package: "cardinal"),
                .product(name: "Sparse", package: "sparse"),
                .product(name: "Threefry", package: "threefry"),
            ]
        ),
        .target(
            name: "Eigen Test Support",
            dependencies: [
                .target(name: "Eigen"),
                .product(name: "Sparse Test Support", package: "sparse"),
            ]
        ),
        .testTarget(
            name: "Eigen Tests",
            dependencies: [
                .target(name: "Eigen"),
                .target(name: "Eigen Test Support"),
                .product(name: "Sparse Test Support", package: "sparse"),
            ]
        ),
    ],
    swiftLanguageModes: [.v6]
)

for target in package.targets where ![.system, .binary, .plugin, .macro].contains(target.type) {
    target.swiftSettings =
        (target.swiftSettings ?? []) + [
            .strictMemorySafety(),
            .enableUpcomingFeature("ExistentialAny"),
            .enableUpcomingFeature("InternalImportsByDefault"),
            .enableUpcomingFeature("MemberImportVisibility"),
            .enableUpcomingFeature("NonisolatedNonsendingByDefault"),
            .enableUpcomingFeature("InferIsolatedConformances"),
            .enableExperimentalFeature("Lifetimes"),
            .treatAllWarnings(as: .error),
        ]
}

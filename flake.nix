{
  description = "libneo - Fortran library for plasma physics codes";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
    flake-utils.url = "github:numtide/flake-utils";
    fortio = {
      url = "github:lazy-fortran/fortio/2013bba9f0d811737c1590d6b71b42f42ff442dc";
      flake = false;
    };
    fortstd = {
      url = "github:lazy-fortran/fortstd/3976edc68dadd33e9f91423abbd62d7ad615d487";
      flake = false;
    };
    # Pins of Fortio and FortStd.
    fortzip = {
      url = "github:lazy-fortran/fortzip/17fa20a5f757f092c27b98d56ab15cd881552c05";
      flake = false;
    };
    fortrt = {
      url = "github:lazy-fortran/fortrt/47ae7ab105b1228c1b4d8feec47d11c43a0f17d2";
      flake = false;
    };
    fortnum = {
      url = "github:lazy-fortran/fortnum/29ffb6df7b736895a3e73eb8a3fe8c7d8098e72d";
      flake = false;
    };
    fortfem = {
      url = "github:lazy-fortran/fortfem/8bde5bb86f9df6e37528b8a2f49178a77d8418d7";
      flake = false;
    };
    # FortFEM's own CMake pin of its sparse solver dependency.
    fortsparse = {
      url = "github:lazy-fortran/fortsparse/c7827d9205307d8875d7e0c473899ae59d185a42";
      flake = false;
    };
  };

  outputs = { self, nixpkgs, flake-utils, fortio, fortstd, fortzip, fortrt, fortnum, fortfem, fortsparse }:
    flake-utils.lib.eachDefaultSystem (system:
      let
        pkgs = import nixpkgs { inherit system; };

        python = pkgs.python3.withPackages (ps: [
          ps.numpy
          ps.scipy
        ]);

        buildDeps = [
          pkgs.openmpi
          pkgs.openblas
          pkgs.lapack
          pkgs.fftw
          pkgs.gsl
          pkgs.curl
        ];

        nativeDeps = [
          pkgs.cmake
          pkgs.ninja
          pkgs.gfortran
          pkgs.pkg-config
        ];
      in
      {
        packages.default = pkgs.stdenv.mkDerivation {
          pname = "libneo";
          version = "0.0.0-dev";
          src = self;

          nativeBuildInputs = nativeDeps;
          buildInputs = buildDeps ++ [ python ];

          cmakeFlags = [
            "-DLIBNEO_BUILD_TESTING=OFF"
            "-DFETCHCONTENT_SOURCE_DIR_FORTIO=${fortio}"
            "-DFETCHCONTENT_SOURCE_DIR_FORTSTD=${fortstd}"
            "-DFETCHCONTENT_SOURCE_DIR_FORTZIP=${fortzip}"
            "-DFETCHCONTENT_SOURCE_DIR_FORTRT=${fortrt}"
            "-DFETCHCONTENT_SOURCE_DIR_FORTNUM=${fortnum}"
            "-DFETCHCONTENT_SOURCE_DIR_FORTFEM=${fortfem}"
            "-DFETCHCONTENT_SOURCE_DIR_FORTSPARSE=${fortsparse}"
          ];
        };

        devShells.default = pkgs.mkShell {
          name = "libneo-dev";

          packages = nativeDeps ++ buildDeps ++ [
            pkgs.fftw.dev
            pkgs.gsl.dev
            pkgs.git
            python
          ];

          shellHook = ''
            echo "libneo dev shell (all deps from nix)"
            echo "  cmake -S . -B build -G Ninja && cmake --build build"
          '';
        };
      });
}

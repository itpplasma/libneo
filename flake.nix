{
  description = "libneo - Fortran library for plasma physics codes";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
    flake-utils.url = "github:numtide/flake-utils";
    fortio = {
      url = "github:lazy-fortran/fortio/26889d0c1b6c54c99e2d6d8e7f9f38c3e490c316";
      flake = false;
    };
    fortstd = {
      url = "github:lazy-fortran/fortstd/24708b47ec0039780f0124eebf9f0264a169d130";
      flake = false;
    };
    # Pins of Fortio and FortStd.
    fortzip = {
      url = "github:lazy-fortran/fortzip/afb5e2454cfc8810fcd5f9437928fb54b84c4e69";
      flake = false;
    };
    fortrt = {
      url = "github:lazy-fortran/fortrt/017ad44c4b0311ecbdb28676af220da0d02407a0";
      flake = false;
    };
    fortnum = {
      url = "github:lazy-fortran/fortnum/3ca42bfff96c50ee81cd7db2a7724cedd3568be5";
      flake = false;
    };
    fortfem = {
      url = "github:lazy-fortran/fortfem/ec09a2a98bc21d8d575a141a02bb572361e9b17f";
      flake = false;
    };
    # FortFEM's own CMake pin of its sparse solver dependency.
    fortsparse = {
      url = "github:lazy-fortran/fortsparse/512c04987c2cf03b3bb21e07954a5780ce3354c3";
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

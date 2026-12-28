#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Mar 23 10:17:41 2016

@author: Christopher Albert
"""
import numpy as np
import libneo
from efit_to_boozer.boozer import *

length_cgs_to_si = 1e-2
debug = False


def _boozer_float_format(precision, default):
  if precision is None:
    return default
  if precision != 16:
    raise ValueError("precision must be None (historical format) or 16")
  return "24.16e"

def write_boozer_head(filename, version, shot: int, m0b, n0b, nsurf_fmt, nfp, psi_tor_a, aminor, Rmajor, *, precision=None, toroidal_sign=None):
  import getpass
  float_format = _boozer_float_format(precision, "12.6e")

  global_variables_head_line=" m0b   n0b  nsurf  nper    flux [Tm^2]        a [m]          R [m]"

  with open(filename, 'w') as outfile:
    # NEO-2 skips exactly five lines, so the phase shares the first one.
    phase = {None: "", 1: ", phase m theta + n nper phi", -1: ", phase m theta - n nper phi"}
    outfile.write("CC Boozer-coordinate data file" + phase[toroidal_sign] + "\n")
    outfile.write("CC Version: " + version + '\n')
    outfile.write("CC Author: " + getpass.getuser() + '\n')
    outfile.write("CC shot: {:4d}".format(shot) + '\n')
    outfile.write(global_variables_head_line + '\n')
    outfile.write("{:4d}  {:4d}  {:3d} {:4d}  ".format(m0b, n0b, nsurf_fmt, nfp))
    outfile.write(f"{psi_tor_a:{float_format}}   {aminor:{float_format}}   {Rmajor:{float_format}}")
    outfile.write("\n")

def append_boozer_block_head(filename, s, iota, bsubvB, bsubuB, pprime, vp, enfp, *, precision=None):
  import numpy as np
  import scipy.constants

  mu0 = scipy.constants.mu_0

  _append_boozer_block_head(filename, s, iota,
    -2.0*np.pi/mu0*bsubvB/enfp, -2.0*np.pi/mu0*bsubuB, pprime,
    -4.0*np.pi**2*vp/enfp, precision=precision)

def _append_boozer_block_head(filename, s, iota, Jpol_divided_by_nper, Itor, pprime, sqrt_g_00, *, precision=None):
  float_format = " {:" + _boozer_float_format(precision, "16.8e") + "}"
  with open(filename, 'a') as outfile:
    outfile.write('        s               iota           Jpol/nper          '+
    'Itor            pprime         sqrt g(0,0)\n')
    outfile.write('                                          [A]           '+
    '[A]             [Pa]         (dV/ds)/nper\n')
    outfile.write(float_format.format(s))
    outfile.write(float_format.format(iota))
    outfile.write(float_format.format(Jpol_divided_by_nper))
    outfile.write(float_format.format(Itor))
    outfile.write(float_format.format(pprime))
    outfile.write(float_format.format(sqrt_g_00))
    outfile.write('\n')

def append_boozer_block(filename, mb, nb, rmnb, zmnb, vmnb, bmnb, enfp, *, precision=None):
  from numpy import array, int32
  _append_boozer_block(filename, mb, array(nb/enfp, dtype=int32),
      rmnb.real, -rmnb.imag,
      zmnb.real, -zmnb.imag,
      vmnb.real, -vmnb.imag,
      bmnb.real, -bmnb.imag, precision=precision)

def _append_boozer_block(filename, mb, nb, rmnc, rmns, zmnc, zmns, vmnc, vmns, bmnc, bmns, *, precision=None):
  float_format = " {:" + _boozer_float_format(precision, "16.8e") + "}"
  pair_format = float_format + float_format
  with open(filename, 'a') as f:
    f.write('    m    n      rmnc [m]         rmns [m]         zmnc [m]  '+
            '       zmns [m]         vmnc [ ]         vmns [ ]         '+
            'bmnc [T]         bmns [T]\n')
    for k in range(len(mb)):
      f.write(' {:4d} {:4d}'.format(mb[k], nb[k]))
      f.write(pair_format.format(rmnc[k], rmns[k]))
      f.write(pair_format.format(zmnc[k], zmns[k]))
      f.write(pair_format.format(vmnc[k], vmns[k]))
      f.write(pair_format.format(bmnc[k], bmns[k]))
      f.write('\n')

def append_boozer_block_stellerator_symmetry(filename, mb, nb, rmnc, zmns, vmns, bmnc, enfp, *, precision=None):
  from numpy import array, int32
  _append_boozer_block_stellerator_symmetry(filename,
                                            mb,
                                            array(nb/enfp, dtype=int32),
                                            rmnc,
                                            zmns,
                                            vmns,
                                            bmnc, precision=precision)

def _append_boozer_block_stellerator_symmetry(filename, mb, nb, rmnc, zmns, vmns, bmnc, *, precision=None):
  float_format = " {:" + _boozer_float_format(precision, "16.8e") + "}"
  with open(filename, 'a') as f:
    f.write('    m    n      rmnc [m]         zmns [m]  '+
            '       vmns [ ]         bmnc [T]\n')
    for k in range(len(mb)):
      f.write(' {:4d} {:4d}'.format(mb[k], nb[k]))
      f.write(float_format.format(rmnc[k]))
      f.write(float_format.format(zmns[k]))
      f.write(float_format.format(vmns[k]))
      f.write(float_format.format(bmnc[k]))
      f.write('\n')


def stated_toroidal_sign(comments):
  """Toroidal sign that the comments of a Boozer file state, or None."""
  text = ' '.join(comments)
  signs = {sign for name, sign in (('Strumberger', 1), ('phase m theta + n nper phi', 1),
                                   ('Geiger', -1), ('phase m theta - n nper phi', -1)) if name in text}
  return signs.pop() if len(signs) == 1 else None


def poloidal_orientation(m, rmnc, rmns, zmnc, zmns):
  """+1 if theta turns from +R to +Z at phi_B = 0, else -1.

  (s, theta, phi) is left-handed for +1 and right-handed for -1.
  """
  import numpy as np

  m = np.asarray(m)
  theta = 2*np.pi*np.arange(2*np.abs(m).max() + 1)/(2*np.abs(m).max() + 1)
  c, s = np.cos(np.multiply.outer(theta, m)), np.sin(np.multiply.outer(theta, m))
  return 1 if np.sum((c @ rmnc + s @ rmns)*(c @ (m*zmns) - s @ (m*zmnc))) > 0 else -1


def toroidal_sign(bc, default=None):
  """Sign s of the toroidal convention of a BoozerFile.

  s = +1: phase m theta + n nper phi_B, phi = phi_B + 2 pi/nper v (Strumberger)
  s = -1: phase m theta - n nper phi_B, phi = phi_B - 2 pi/nper v (Geiger)

  Boozer coordinates have |B| |e_phi + iota e_theta| = const on a surface.
  With the wrong s the file describes the mirror image, where this holds
  only for -iota. The sign with the smaller variation is returned, unless the
  comments name the source or the phase. A file without geometry has the sign
  default, or -1 with a warning.
  """
  import warnings
  import numpy as np

  axis = [r for m, n, r in zip(bc.m[0], bc.n[0], bc.rmnc[0]) if m == 0 and n == 0]
  stated = getattr(bc, 'stated_sign', None)
  if not axis or axis[0] <= 0:
    if stated is None and default is None:
      warnings.warn('The Boozer file does not name its toroidal convention and has no equilibrium '
                    'geometry to find it. Phase m theta - n nper phi (J. Geiger) is assumed.')
      default = -1
    return default if stated is None else stated

  variation = {}
  for sign in (1, -1):
    variation[sign] = 0.0
    for k in {0, bc.nsurf//2, bc.nsurf - 1}:
      m, n = np.array(bc.m[k]), sign*bc.nper*np.array(bc.n[k])
      nt = max(2*np.abs(m).max(), 16) + 1
      nz = 2*np.abs(bc.n[k]).max() + 1
      theta, phi = np.meshgrid(2*np.pi*np.arange(nt)/nt, 2*np.pi/bc.nper*np.arange(nz)/nz)
      phase = np.multiply.outer(theta.ravel(), m) + np.multiply.outer(phi.ravel(), n)
      c, s = np.cos(phase), np.sin(phase)

      def value_and_derivative(name):
        """Value and derivative along the field line, d/dphi + iota d/dtheta."""
        fc, fs = (np.array(getattr(bc, name + part)[k]) for part in 'cs')
        along = n + bc.iota[k]*m
        return c @ fc + s @ fs, c @ (along*fs) - s @ (along*fc)

      r, dr = value_and_derivative('rmn')
      dz = value_and_derivative('zmn')[1]
      dphi = 1.0 + sign*2*np.pi/bc.nper*value_and_derivative('vmn')[1]
      x = value_and_derivative('bmn')[0]*np.sqrt(dr**2 + dz**2 + (r*dphi)**2)
      variation[sign] += np.std(x)/np.mean(x)
  if stated is None:
    return min((-1, 1), key=variation.get)
  if variation[-stated] < 0.5*variation[stated]:
    raise ValueError('The geometry of the Boozer file contradicts the toroidal convention in its comments')
  return stated


class BoozerFile:
  """Storing the information in a boozer file.

  This class is designed to store the information of a boozer file.

  Note that there are different versions of boozer files.
  So far this class can read two of them. The first one is those of
  Strumberger, the second is called 'other' until a better name is
  found.
  They differ in the number of modes present in the file, the number of
  columns ('other' has only the real values) and in the order of the
  modes.
  Note that the functions were written with the order of 'Strumberger'
  in mind, thus they might not work with 'other' (except for
  'read_boozer').
  """
  # Note: order due to history, only Strumberger was handled in the beginning.
  file_versions_to_read = {'Strumberger': 0, 'other': 1}

  file_version = file_versions_to_read['other']

  # Toroidal sign from the comments, None if they do not state it.
  stated_sign = None

  def initialize(self):
    self.comments = []
    self.m0b = 0
    self.n0b = 0
    self.nsurf = 0
    self.nper = 0
    self.flux = 0.0 #[Tm^2]
    self.a = 0.0
    self.R = 0.0 # [m]

    self.s = []
    self.iota = []
    self.Jpol_divided_by_nper = []
    self.Itor = []
    self.pprime = []
    self.sqrt_g_00 = []

    self.m = []
    self.n = []
    self.rmnc = [] # [m]
    self.rmns = [] # [m]
    self.zmnc = [] # [m]
    self.zmns = [] # [m]
    self.vmnc = []
    self.vmns = []
    self.bmnc = [] # [T]
    self.bmns = [] # [T]


  def read_boozer(self, filename: str):
    """Reads information from a file, whose name is given as a string.

    This routine will read the content of file 'filename', assuming it
    is a boozer file (thus expecting a specific format).
    The comments are available in a list, each line an entry.
    Global fields are available as simple elements.
    Fields that depend on radius are lists, those that depend on radius
    and mode number lists of lists.
    """

    with open(filename) as f:
      lines = f.readlines()

    # Get header information, e.g. comments and sizes.
    for lineindex in range(len(lines)):
      line = lines[lineindex]
      if (len(line) > 2):
        # Comments start with 'CC' followed by a whitespace.
        if (line.split()[0] == 'CC'):
          self.comments.append(line[2+1:]) # 2+1 to ignore 'CC' and the following whitespace.

        if (lineindex > 1):
          if ((lines[lineindex-1].split())[0] == 'm0b'):
            self.m0b = int((lines[lineindex].split())[0])
            self.n0b = int((lines[lineindex].split())[1])
            self.nsurf = int((lines[lineindex].split())[2])
            self.nper = int((lines[lineindex].split())[3])
            self.flux = float((lines[lineindex].split())[4])
            self.a = float((lines[lineindex].split())[5])
            self.R = float((lines[lineindex].split())[6])
            break

    self.check_which_file_version()
    self.stated_sign = stated_toroidal_sign(self.comments)

    blocklines = []

    blockindex = -1
    for lineindex in range(len(lines)):
      line = lines[lineindex]
      if (line.split()[0] == 's'):
        blockindex += 1
        blocklines.append([])

      if (blockindex >= 0 and len(line) > 0):
        blocklines[blockindex].append(line)

    if (len(blocklines) != self.nsurf):
      print('m0b = ' + str(self.m0b))
      print('n0b = ' + str(self.n0b))
      print('nsurf = ' + str(self.nsurf))
      print('nper = ' + str(self.nper))
      print('flux = ' + str(self.flux))
      print('a = ' + str(self.a))
      print('R = ' + str(self.R))
      print(str(len(blocklines)) + ' != ' + str(self.nsurf))
      raise Exception

    head_number_of_lines = 4
    if (self.file_version == self.file_versions_to_read['Strumberger']):
      # Strumberger format +1 for zero mode, and n modes go from -n to n,
      # so also +1 for the zero mode.
      expected_block_length = (self.m0b + 1)*(2*self.n0b + 1)
    elif (self.file_version == self.file_versions_to_read['other']):
      # other format: m = 0 has only n+1 positive modes, while other m
      # modes have positivie and negative n, so 2n+1 for each
      expected_block_length = 1*(self.n0b + 1) + self.m0b*(2*self.n0b + 1)

    for i in range(self.nsurf):
      if (len(blocklines[i]) != expected_block_length + head_number_of_lines):
        print("ERROR: number of lines in block does not match expectation (modes+header)")
        print(str(len(blocklines[i])) + ' != ' + str(expected_block_length) + ' + ' + str(head_number_of_lines))
        raise Exception

      self.m.append([])
      self.n.append([])
      self.rmnc.append([])
      self.rmns.append([])
      self.zmnc.append([])
      self.zmns.append([])
      self.vmnc.append([])
      self.vmns.append([])
      self.bmnc.append([])
      self.bmns.append([])

      for j in range(0, expected_block_length + head_number_of_lines):
        if (j == 2):
          line_split = blocklines[i][j].split();
          self.s.append(float(line_split[0]))
          self.iota.append(float(line_split[1]))
          self.Jpol_divided_by_nper.append(float(line_split[2]))
          self.Itor.append(float(line_split[3]))
          self.pprime.append(float(line_split[4]))
          self.sqrt_g_00.append(float(line_split[5]))

        if (j > 3):
          line_split = blocklines[i][j].split();
          # Consider different formats(?)
          if (len(line_split) == 10):
            self.m[i].append(int(line_split[0]))
            self.n[i].append(int(line_split[1]))
            self.rmnc[i].append(float(line_split[2]))
            self.rmns[i].append(float(line_split[3]))
            self.zmnc[i].append(float(line_split[4]))
            self.zmns[i].append(float(line_split[5]))
            self.vmnc[i].append(float(line_split[6]))
            self.vmns[i].append(float(line_split[7]))
            self.bmnc[i].append(float(line_split[8]))
            self.bmns[i].append(float(line_split[9]))
          elif (len(line_split) == 6):
            self.m[i].append(int(line_split[0]))
            self.n[i].append(int(line_split[1]))
            self.rmnc[i].append(float(line_split[2]))
            self.rmns[i].append(0.0)
            self.zmnc[i].append(0.0)
            self.zmns[i].append(float(line_split[3]))
            self.vmnc[i].append(0.0)
            self.vmns[i].append(float(line_split[4]))
            self.bmnc[i].append(float(line_split[5]))
            self.bmns[i].append(0.0)
          else:
            print('Unknown format of the boozer file. Number of elements: ' + str(len(line_split)))
            print('Can handle 6 and 10.')
            raise Exception

    self._read_from = filename

  def check_which_file_version(self):
    """
    Check comments to determine which type of boozer file this is.

    So far two versions of boozer files can be read:
    - Strumberger
    - an unnamed version
    """
    for c in self.comments:
      if 'Strumberger' in c:
        self.file_version = self.file_versions_to_read['Strumberger']
        return

  def get_rbeg(self):
    rbeg = []
    for radial_position in self.rmnc:
      rbeg.append(sum(radial_position))

    return rbeg

  def get_zbeg(self):
    zbeg = []
    for radial_position in self.zmnc:
      zbeg.append(sum(radial_position))

    return zbeg

  def get_bbeg(self):
    bbeg = []
    for radial_position in self.bmnc:
      bbeg.append(sum(radial_position))

    return bbeg

  def get_iota(self):

    return self.iota

  def __init__(self, filename: str):
    """Init routine which takes a string, representing the file to read.
    """
    self.initialize()

    if filename != '':
      if filename.endswith('nc'):
        self.convert_vmec_to_boozer(filename)
      else:
        self.read_boozer(filename)

  def write(self, filename: str, *, precision=None):
    write_boozer_head(filename, '', 0, self.m0b, self.n0b, self.nsurf,
      self.nper, self.flux, self.a, self.R, precision=precision, toroidal_sign=self.stated_sign)

    for i in range(self.nsurf):
      _append_boozer_block_head(filename, self.s[i], self.iota[i],
        self.Jpol_divided_by_nper[i], self.Itor[i], self.pprime[i],
        self.sqrt_g_00[i], precision=precision)
      _append_boozer_block(filename, self.m[i], self.n[i],
        self.rmnc[i], self.rmns[i],
        self.zmnc[i], self.zmns[i],
        self.vmnc[i], self.vmns[i],
        self.bmnc[i], self.bmns[i], precision=precision)

  def contours_in_r_z_plane(self, phi: float, nplotsurf: int, outfile: str, add_last_flux_surface:bool = False):
    """Write outfile with contours based on data, at specified toroidal angle.

    Output data is first column for R, second for Z, with contours
    seperated by empty lines. This is intended for plotting with
    gnuplot, where the empty lines will cause different contours not to
    be connected. File can also be load'ed with octave/matlab, but then
    seperation into contours is lost.
    Note that contours are closed, i.e. the first point is also added as
    last point.

    Example:
    --------
      contours_in_r_z_plane(phi=0.0, nplotsurf=20, outfile="rz_contours.dat")

    Input:
    ------
    phi: toroidal angle (in units of pi) at which to compute the contours.
    nplotsurf: number of flux surfaces to calculate (output will contain
      one contour less).
    outfile: string, name of the file in which to store the data.
    add_last_flux_surface: bool, if true then the last closed flux
      surface is explicitly added to the output. [False]

    output:
    -------
    none

    sideeffects:
    ------------
    Creates a file to which the data is written.

    limitations:
    ------------
    With current implementation first contour is innermost flux surface.
    Subsequent contours, may be further innwards or on top of first
    contour.
    """

    import math

    hrho = 1.0/float(nplotsurf)
    phi = phi*math.pi

    nmodes = (self.m0b+1)*(2*self.n0b+1)
    modfactor = 30
    nt = self.m0b*modfactor

    rho_tor = hrho
    s_plot = rho_tor**2
    s = 0.0
    with open(outfile, 'w') as outfile:

      for k in range(self.nsurf):
        s_old = s
        s = self.s[k]

        if (s > s_plot):
          [Rnew, Znew] = self.get_R_Z(np = nt, phi = phi, ind = k)
          # Add first point at end, to close the lines.
          Rnew.append(Rnew[0])
          Znew.append(Znew[0])

          if k > 0:
            [Rold, Zold] = self.get_R_Z(np = nt, phi = phi, ind = k-1)
            Rold.append(Rold[0])
            Zold.append(Zold[0])
          else:
            Rold = Rnew
            Zold = Znew

          w=(s_plot-s_old)/(s-s_old)
          for i in range(nt+1):
            outfile.write(' {:16.8e}'.format(Rnew[i]*w + Rold[i]*(1.0-w)))
            outfile.write(' {:16.8e}'.format(Znew[i]*w + Zold[i]*(1.0-w)))
            outfile.write('\n')

          outfile.write('\n')

          rho_tor = rho_tor + hrho
          s_plot = rho_tor**2

      if (add_last_flux_surface):
        [Rnew, Znew] = self.get_R_Z(np = nt, phi = phi, ind = -1)
        Rnew.append(Rnew[0])
        Znew.append(Znew[0])
        for i in range(nt+1):
          outfile.write(' {:16.8e}'.format(Rnew[i]))
          outfile.write(' {:16.8e}'.format(Znew[i]))
          outfile.write('\n')


  def get_contours_in_r_z_plane(self, phi: float, nplotsurf: int, add_last_flux_surface:bool = False):
    """Get list of contours based on data, at specified toroidal angle.

    Note that contours are closed, i.e. the first point is also added as
    last point.

    Example:
    --------
      get_contours_in_r_z_plane(phi=0.0, nplotsurf=20)

    Input:
    ------
    phi: toroidal angle (in units of pi) at which to compute the contours.
    nplotsurf: number of flux surfaces to calculate (output will contain
      one contour less).
    add_last_flux_surface: bool, if true then the last closed flux
      surface is explicitly added to the output. [False]

    output:
    -------
    Rs, Zs: lists of numpy arrays of floats. R/Z coordinates for each
      flux surfaces.

    sideeffects:
    ------------
    None

    limitations:
    ------------
    With current implementation first contour is innermost flux surface.
    Subsequent contours, may be further innwards or on top of first
    contour.
    """

    import math

    from numpy import array

    hrho = 1.0/float(nplotsurf)
    phi = phi*math.pi

    nmodes = (self.m0b+1)*(2*self.n0b+1)
    modfactor = 30
    nt = self.m0b*modfactor

    rho_tor = hrho
    s_plot = rho_tor**2
    s = 0.0

    Rs = []
    Zs = []
    for k in range(self.nsurf):
      s_old = s
      s = self.s[k]

      if (s > s_plot):
        [Rnew, Znew] = self.get_R_Z(np = nt, phi = phi, ind = k)
        # Add first point at end, to close the lines.
        Rnew.append(Rnew[0])
        Znew.append(Znew[0])

        if k > 0:
          [Rold, Zold] = self.get_R_Z(np = nt, phi = phi, ind = k-1)
          Rold.append(Rold[0])
          Zold.append(Zold[0])
        else:
          Rold = Rnew
          Zold = Znew

        w=(s_plot-s_old)/(s-s_old)

        Rs.append(array(Rnew)*w + array(Rold)*(1.0-w))
        Zs.append(array(Znew)*w + array(Zold)*(1.0-w))

        rho_tor = rho_tor + hrho
        s_plot = rho_tor**2

    if (add_last_flux_surface):
      [Rnew, Znew] = self.get_R_Z(np = nt, phi = phi, ind = -1)
      Rnew.append(Rnew[0])
      Znew.append(Znew[0])

      Rs.append(Rnew)
      Zs.append(Znew)

    return Rs, Zs


  def get_radial_cut_of_minor_radius(self, poloidal_angle: float):
    """Get radial cut of the minor radius at a specified angle.
    """

    import math

    # \todo correct values for the axis.
    #raxis = self.R
    raxis = sum(self.rmnc[0]) - self.a*math.sqrt(self.s[0])
    zaxis = sum(self.zmnc[0])

    phi = 0

    radii = []

    sign = toroidal_sign(self)
    for k in range(self.nsurf):

      R = sum(rr * math.cos(m*poloidal_angle + sign*self.nper*n*phi) + rc * math.sin(m*poloidal_angle + sign*self.nper*n*phi) for rr, rc, m, n in zip(self.rmnc[k], self.rmns[k], self.m[k], self.n[k]))
      Z = sum(zr * math.cos(m*poloidal_angle + sign*self.nper*n*phi) + zc * math.sin(m*poloidal_angle + sign*self.nper*n*phi) for zr, zc, m, n in zip(self.zmnc[k], self.zmns[k], self.m[k], self.n[k]))

      radii.append( math.sqrt((R - raxis)**2 + (Z - zaxis)**2) )

    return radii

  def get_x_point_range(self, inner_limitf: float, outer_limitf: float):
    """
    Determines the range of flux surfaces 'involved' in forming the
    'x-point'.
    At the moment this is defined as the flux surfaces where the
    derivative of the radius (regarding to index) is negative.
    Own function, so it might be replaced by somethin more elaborate.
    """
    import math
    from numpy import diff

    # Two step apporoach:
    # - first determine the extrema of the radius over index courve, the
    #   index of the o-point is then assumed to be the mean of the two
    #   indices.
    # - Determine the two radii that have (approximately) the same
    #   radius, these are thought to be the field lines that form the
    #   x-point, and thus form the outer part of the magnetic island.

    radiip = self.get_radial_cut_of_minor_radius(math.pi)
    radiip_diff = diff(radiip)

    inner_limit = max(int(inner_limitf*len(radiip)), 1)
    outer_limit = min(int(outer_limitf*len(radiip)), len(radiip)-1)

    x_point_range = [-1, -1];

    for k in range(inner_limit, outer_limit):
      if radiip_diff[k] < 0 and radiip_diff[k-1] > 0:
        x_point_range[0] = k
      if radiip_diff[k] > 0 and radiip_diff[k-1] < 0:
        x_point_range[1] = k

    k_0 = int(abs(x_point_range[1] + x_point_range[0])/2)

    delta_inner = +1.0e9
    delta_outer = +1.0e9
    k_inner = -5
    k_out = +5
    for k in range(inner_limit, outer_limit):
      # Restrict the test to regions outside the extrema, to avoid that
      # a point around k_0 is actually the closest one in radial
      # distance.
      if k < x_point_range[0] and abs(radiip[k] - radiip[k_0]) < delta_inner:
        delta_inner = abs(radiip[k] - radiip[k_0])
        k_inner = k
      if k > x_point_range[1] and abs(radiip[k] - radiip[k_0]) < delta_outer:
        delta_outer = abs(radiip[k] - radiip[k_0])
        k_outer = k

    x_point_range[0] = k_inner
    x_point_range[1] = k_outer

    return x_point_range

  def calculate_island_width(self, x_point_range: list):
    """
    Own function, so it might be replaced by somethin more elaborate.

    input:
    ------
    x_point_range: list with two elementes, giving the index of the
      inner and out flux surface that bound the island.
      If the list should have more elementes, they are ignored.

    output:
    -------
    float, calculated width of the island.
    """
    radii0 = self.get_radial_cut_of_minor_radius(0.0)
    return radii0[x_point_range[1]] - radii0[x_point_range[0]]

  def get_island_width(self):
    """Calculate and return the island width for the magnetic field.
    """

    # Limits in which to search for island/x-point.
    inner_limit = 0.1
    outer_limit = 0.7

    x_point_range = self.get_x_point_range(inner_limit, outer_limit)

    island_width = self.calculate_island_width(x_point_range)

    return island_width

  def get_rho_poloidal(self):
    r"""Calculate and return rho poloidal, by integrating q(s).

    \todo Find a better way to set the point closest to the axis?

    This function will determine rho_poloidal from s grid and
    iota = 1/q = d\psi_{pol} / d\psi_{tor}.
    For this it will integrate iota over s. The integral over the whole
    region serves as normalization constant, so that the values will be
    <= 1.
    \int_{0}^{s} ds' iota(s') /(\int_{0}^{a} ds' iota(s')) = \psi_{\pol} (s) \psi_{\pol}(a) = \rho_{pol}^2
    As s = \rho_{tor}^2, thus a connection between \rho_{tor} and \rho_{pol}
    has been established.

    output:
    -------
    list with values for rho_poloidal as a function.
    """

    from math import sqrt
    from numpy import array
    from scipy.integrate import simpson

    iota = array(self.iota)

    psi_pol_a = simpson(iota, x=self.s)# Order of arguments is y, x.

    rho_poloidal = []

    rho_poloidal.append(0.0)

    for k in range(1+1, len(self.iota)+1):
      rho_poloidal.append(sqrt(simpson(iota[0:k], x=self.s[0:k])/ psi_pol_a))

    # Interpolate first point
    rho_poloidal[0] = sqrt(self.s[0]/self.s[1])*rho_poloidal[1]

    return rho_poloidal

  def write_rho_toroidal_vs_rho_poloidal(self, filename: str):
    """Write rho_tor as function of  rho_pol to a file.

    input:
    ------
    filename: string, that contains name (and path) of the file to write.

    output:
    -------
    none

    sideeffects:
    ------------
    creates file, overwrites file if it already exists.
    """

    from math import sqrt

    rho_poloidal = self.get_rho_poloidal()
    rho_toroidal = [sqrt(f) for f in self.s]

    with open(filename, 'w') as f:
      for [p, t] in zip(rho_poloidal, rho_toroidal):
        f.write("{:13.6e} {:13.6e}\n".format(p, t))

      f.write("\n")

  def get_R_Z(self, np:int = 100, phi:float = 0.0, ind:int = -1):
    """
    Get list of R and Z coordinates for given theta values.

    Returns a list with two lists for R and Z, repectively, that
    contains the values for flux surface with given index for equaly
    spaced theta values.

    input:
    ------
    np: integer, number of points to use for theta grid.
    phi: float, the phi value to use for the calculations. So far this
      can only be a single value. Defaults to 0.0.
    ind: integer, index of the flux surface to use for the calculation.
      Defaults to -1, i.e. the outermost flux surface.

    output:
    -------
    List with two elements R and Z, which are also lists (of floats).
    """
    from math import cos, sin, pi

    R = [0.0 for i in range(np)]
    Z = [0.0 for i in range(np)]

    htheta = 2.0*pi/float(np)
    theta = [htheta*x for x in range(0,np)]
    sign = toroidal_sign(self)
    for i in range(np):
      R[i] = sum(rr * cos(m*theta[i] + sign*self.nper*n*phi) + rc * sin(m*theta[i] + sign*self.nper*n*phi) for rr, rc, m, n in zip(self.rmnc[ind], self.rmns[ind], self.m[ind], self.n[ind]))
      Z[i] = sum(zr * cos(m*theta[i] + sign*self.nper*n*phi) + zc * sin(m*theta[i] + sign*self.nper*n*phi) for zr, zc, m, n in zip(self.zmnc[ind], self.zmns[ind], self.m[ind], self.n[ind]))

    return [R, Z]


  def get_B(self, np:int = 100, phi:float = 0.0, ind:int = -1):
    """
    Get list of B values.

    Returns a list for B, that contains the values for flux surface with
    given index for equaly spaced theta values.

    input:
    ------
    np: integer, number of points to use for theta grid.
    phi: float, the phi value to use for the calculations. So far this
      can only be a single value. Defaults to 0.0.
    ind: integer, index of the flux surface to use for the calculation.
      Defaults to -1, i.e. the outermost flux surface.

    output:
    -------
    List of floats, the values of B.
    """
    from math import cos, sin, pi

    B = [0.0 for i in range(np)]

    htheta = 2.0*pi/float(np)
    theta = [htheta*x for x in range(0,np)]
    sign = toroidal_sign(self)
    for i in range(np):
      B[i] = sum(br * cos(m*theta[i] + sign*self.nper*n*phi) + bc * sin(m*theta[i] + sign*self.nper*n*phi) for br, bc, m, n in zip(self.bmnc[ind], self.bmns[ind], self.m[ind], self.n[ind]))

    return B


  def get_dR_dl(self, ind:int = -1, np:int = 100):
    """
    Get derivative of major radius R as a function of arc length l.

    For a given radial surface index calculate the derivative of the
    major radius R as a function of arc length l in a poloidal plane.

    Note: 'usual order' of arc length is outboard side, top, inboard
    side, bottom. Not sure how this is affected by sign conventions.

    input:
    ------
    ind: integer, index of the surface to use. Defaults to -1, i.e. the
        outermost surface.
    np: integer, number of poloidal points to use for calculatiing the
        derivative. Defaults to 100.
    """

    from math import sqrt

    phi = 0.0
    R = [0.0 for i in range(np)]
    Z = [0.0 for i in range(np)]
    l = [0.0 for i in range(np)]
    dR_dl = [0.0 for i in range(np)]

    [R, Z] = self.get_R_Z(np, phi, ind)

    # Calculate l
    l[0] = 0
    for i in range(1, np):
      l[i] = l[i-1] + sqrt((R[i]-R[i-1])**2 + (Z[i]-Z[i-1])**2)

    # Calculate dR/dl with forward difference
    for i in range(1, np-1):
      dR_dl[i] = (R[i+1] - R[i]) / (l[i+1] - l[i])
    # Last point calculated explicitly, note order in denumerator, this
    # is necessary to get the correct sign due to the jump in l.
    dR_dl[np-1] = (R[0] - R[np-1]) / (l[np-1] - l[0])

    return [dR_dl, l]


  def convert_vmec_to_boozer(self, filename: str, mboz: int = None, nboz: int = None):
    """Fill this object with the Boozer spectra of a VMEC file, from booz_xform.

    The phase is m theta + n nper phi, as NEO-2 reads it with inp_swi = 9, and
    the currents and sqrt(g) have the signs of these left-handed coordinates.
    booz_xform_to_bc writes the phase m theta - n nper phi instead.

    input:
    ------
    filename: string, name (and maybe path), of the vmec file to convert.
    mboz, nboz: integers, largest poloidal mode number plus one and largest
      toroidal mode number per field period. [4 times those of R and Z]
    """
    import booz_xform
    import numpy as np
    from netCDF4 import Dataset
    from scipy.constants import mu_0

    with Dataset(filename) as data:
      get = lambda name: np.array(data[name][:])
      ntor, vp = int(get('ntor')), get('vp')[1:]
      mpol = int(get('mpol'))
      self.flux = float(get('phi')[-1])
      self.a, self.R = float(get('Aminor_p')), float(get('Rmajor_p'))

    b = booz_xform.Booz_xform()
    b.verbose = 0
    b.read_wout(str(filename))
    b.mboz = 4*mpol if mboz is None else mboz
    b.nboz = 4*ntor if nboz is None else nboz
    b.run()

    self.stated_sign = 1
    self.nper = int(b.nfp)
    self.nsurf = len(b.s_b)
    self.m0b, self.n0b = int(b.mboz) - 1, int(b.nboz)
    self.s = list(b.s_b)
    self.iota = list(b.iota)
    self.Jpol_divided_by_nper = list(-2.0*np.pi/mu_0*b.Boozer_G/self.nper)
    self.Itor = list(-2.0*np.pi/mu_0*b.Boozer_I)
    self.pprime = [0.0]*self.nsurf
    self.sqrt_g_00 = list(-4.0*np.pi**2*vp/self.nper)

    m, n = b.xm_b, -(b.xn_b//self.nper)
    # The modes with m = 0 have n >= 0 in the file, so their phase is reversed.
    flip = m == 0
    n = np.where(flip, -n, n)
    odd = np.where(flip, -1.0, 1.0)[:, None]
    zero = np.zeros_like(b.bmnc_b)
    to_turns = -self.nper/(2.0*np.pi)
    spectra = dict(
        rmnc=b.rmnc_b, zmns=odd*b.zmns_b, vmns=to_turns*odd*b.numns_b, bmnc=b.bmnc_b,
        rmns=odd*b.rmns_b if b.asym else zero, zmnc=b.zmnc_b if b.asym else zero,
        vmnc=to_turns*b.numnc_b if b.asym else zero, bmns=odd*b.bmns_b if b.asym else zero)
    self.m = [list(m)]*self.nsurf
    self.n = [list(n)]*self.nsurf
    for name, values in spectra.items():
      setattr(self, name, [list(v) for v in values.T])


  def extract_pert_field(self, filename_base:str, filename_ext:str=''):
    """Extrakt toroidal modes from a boozer file.

    Take a file with many toroidal modes and write boozer files with one
    toroidal mode in each.

    input:
    ------
    file_base: string, base name for output files (without file extension),
      Output file names will be 'file_base-n#mode[.file_ext]', where
      '#mode' is replaced with the mode number.
    file_ext: string, file extension of output files. If not passed or
      empty, it is assumed there is no file extension.
    """

    import numpy as np

    print('Basic parameters: m0 {} n0 {} nsurf {} nper {}\n'.format(self.m0b, self.n0b,
        self.nsurf, self.nper))

    # get the highest toroidal perturbation mode number
    n_pert_max = max(max(self.n))

    m = np.array(list(set(self.m[0])))
    n = np.array(list(set(self.n[0])))
    # check m > -inf
    check_m_symm = sum(m[::-1] + m) == 0
    # check n >= 0
    check_n_symm = sum(n[::-1] + n - self.n0b) == 0
    # specify switch for mapping Foruier coefficients
    if (check_m_symm and check_n_symm): # this is the wanted spectrum
      sw_spec = 1;
    else:
      # check m >= 0
      check_m_symm = sum(m[::-1] + m - self.m0b) == 0
      # check n > -inf
      check_n_symm = sum(n[::-1] + n) == 0
      if (check_m_symm and check_n_symm): # Fourier coefficients must be mapped
        sw_spec = 2
      else:
        raise ValueError('Check your Boozer file (mode numbers)!')

    # change now n0b and m0b according to perturbation
    # ~ dline(2) = 0; # only 1 toroidal mode number per file
    # ~ switch sw_spec
    # ~ case 1
      # ~ dline(1) = self.m0b;
    # ~ case 2
      # Requires additional header for the n equal zero mode.
      # ~ data_c0(1:k_def)=data_c(1:k_def);
      # ~ data_c0{k_def} = sprintf(' %d    %d    %d   %d   %.6e   %.5f   %.5f', dline);
      # ~ dline(1) = self.m0b * 2; # because of negative perturbations

    # ~ data_c{k_def} = sprintf(' %d    %d    %d   %d   %.6e   %.5f   %.5f', dline);

    # open the output files for the different (toroidal) perturbation
    # mode numbers
    perturbation_files = []

    for n_pert in range(n_pert_max+1):
      perturbation_files.append(BoozerFile(filename=''))

      # Set values
      perturbation_files[-1].comments = self.comments
      perturbation_files[-1].stated_sign = self.stated_sign
      if n_pert > 0:
        perturbation_files[-1].m0b = 2*self.m0b
      else:
        perturbation_files[-1].m0b = self.m0b
      perturbation_files[-1].n0b = 0 # not self.n0b, as output should have only one mode
      perturbation_files[-1].nsurf = self.nsurf
      perturbation_files[-1].nper = self.nper
      perturbation_files[-1].flux = self.flux
      perturbation_files[-1].a = self.a
      perturbation_files[-1].R = self.R

      # Set flux surface quantities - these should be the same for all files.
      perturbation_files[-1].s = self.s
      perturbation_files[-1].iota = self.iota
      perturbation_files[-1].Jpol_divided_by_nper = self.Jpol_divided_by_nper
      perturbation_files[-1].Itor = self.Itor
      perturbation_files[-1].pprime = self.pprime
      perturbation_files[-1].sqrt_g_00 = self.sqrt_g_00

    print('Start to go through flux surfaces.\n')

    # separate spectra accodring to toroidal mode number and
    # write data into separate files
    for surface_index in range(self.nsurf):

      # extract single (toroidal) perturbations
      if (sw_spec == 2):
        # n_pert = 0 part
        L = np.array(self.n[surface_index]) == 0

        perturbation_files[0].m.append(list(np.array(self.m[surface_index])[L]))
        perturbation_files[0].n.append(list(np.array(self.n[surface_index])[L]))
        perturbation_files[0].rmnc.append(list(np.array(self.rmnc[surface_index])[L]))
        perturbation_files[0].rmns.append(list(np.array(self.rmns[surface_index])[L]))
        perturbation_files[0].zmnc.append(list(np.array(self.zmnc[surface_index])[L]))
        perturbation_files[0].zmns.append(list(np.array(self.zmns[surface_index])[L]))
        perturbation_files[0].vmnc.append(list(np.array(self.vmnc[surface_index])[L] / self.nper))
        perturbation_files[0].vmns.append(list(np.array(self.vmns[surface_index])[L] / self.nper))
        perturbation_files[0].bmnc.append(list(np.array(self.bmnc[surface_index])[L]))
        perturbation_files[0].bmns.append(list(np.array(self.bmns[surface_index])[L]))

        for n_pert in range(1, n_pert_max+1):

            # ~ data_new = zeros(2*self.m0b+1,ncol_spec)
            L1 = np.array(self.n[surface_index]) == -n_pert
            L2 = np.array(self.n[surface_index]) == +n_pert
            L_m0 = np.array(self.m[surface_index]) == 0
            Lm = np.logical_and(np.logical_not(L_m0), L1)

            # ~ data_new(1:self.m0b,:) = [-spec_num(~L_m0&L1,1),...
                # ~ abs(spec_num(~L_m0&L1,2)),spec_num(~L_m0&L1,3:end)];
            # ~ # sin()-contribution
            # ~ data_new(1:self.m0b,4:2:end)=-data_new(1:self.m0b,4:2:end);

            # ~ data_new(self.m0b+1:2*self.m0b+1,:)=[spec_num(L2,1),...
                # ~ abs(spec_num(L2,2)),spec_num(L2,3:end)];
            # ~ [~,ind]=sort(data_new(:,1));
            # ~ data_new=data_new(ind,:);

            m = list(-np.array(self.m[surface_index])[Lm]) + list(np.array(self.m[surface_index])[L2])
            n = list(abs(np.array(self.n[surface_index])[Lm])) + list(np.array(self.n[surface_index])[L2])
            rmnc = list(+np.array(self.rmnc[surface_index])[Lm]) + list(np.array(self.rmnc[surface_index])[L2])
            rmns = list(-np.array(self.rmns[surface_index])[Lm]) + list(np.array(self.rmns[surface_index])[L2])
            zmnc = list(+np.array(self.zmnc[surface_index])[Lm]) + list(np.array(self.zmnc[surface_index])[L2])
            zmns = list(-np.array(self.zmns[surface_index])[Lm]) + list(np.array(self.zmns[surface_index])[L2])
            vmnc = list(+np.array(self.vmnc[surface_index])[Lm]) + list(np.array(self.vmnc[surface_index])[L2])
            vmns = list(-np.array(self.vmns[surface_index])[Lm]) + list(np.array(self.vmns[surface_index])[L2])
            bmnc = list(+np.array(self.bmnc[surface_index])[Lm]) + list(np.array(self.bmnc[surface_index])[L2])
            bmns = list(-np.array(self.bmns[surface_index])[Lm]) + list(np.array(self.bmns[surface_index])[L2])

            m, n, rmnc, rmns, zmnc, zmns, vmnc, vmns, bmnc, bmns = map(list, zip(*sorted(zip(m, n, rmnc, rmns, zmnc, zmns, vmnc, vmns, bmnc, bmns))))

            perturbation_files[n_pert].m.append(m)
            perturbation_files[n_pert].n.append(n)
            perturbation_files[n_pert].rmnc.append(rmnc)
            perturbation_files[n_pert].rmns.append(rmns)
            perturbation_files[n_pert].zmnc.append(zmnc)
            perturbation_files[n_pert].zmns.append(zmns)
            perturbation_files[n_pert].vmnc.append(vmnc)
            perturbation_files[n_pert].vmns.append(vmns)
            perturbation_files[n_pert].bmnc.append(bmnc)
            perturbation_files[n_pert].bmns.append(bmns)

    print('Finished to go through flux surfaces.')

    for perturbation_file in perturbation_files:
      perturbation_file.write(filename_base + '-n{}.'.format(perturbation_file.n[0][0]) + filename_ext)


def main():
  import argparse

  parser = argparse.ArgumentParser(
      description="Convert a VMEC file to Boozer files for NEO-2, one with all "
                  "modes and one for each toroidal mode number")
  parser.add_argument("wout", help="VMEC wout file (NetCDF)")
  parser.add_argument("--mboz", type=int, help="largest poloidal mode number plus one")
  parser.add_argument("--nboz", type=int, help="largest toroidal mode number per period")
  args = parser.parse_args()

  b = BoozerFile(filename='')
  b.convert_vmec_to_boozer(args.wout, args.mboz, args.nboz)
  b.write(args.wout + '.bc')
  b.extract_pert_field(filename_base=args.wout, filename_ext='bc')


if __name__ == "__main__":
  main()

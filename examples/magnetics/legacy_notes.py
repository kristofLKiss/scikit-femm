
## -----------------------------------------------------------------------------------------------------------------##
## Stuff from old femm wrapper that is not yet implemented here:
    #
    # # problem commands for the magnetic problem
    # def magnetic_problem(self, freq, unit: LengthUnit, type, precision=1e-8, depth=1, minangle=30, acsolver=0, domain=0,polyord=1):
    #     """
    #      Definition of the magnetic problem, like probdef(0,'inches','axi',1e-8,0,30);
    #
    #      :param freq: Frequency in Hertz (required)
    #      :param unit: "inches","millimeters","centimeters","mils","meters, and"micrometers" (required)
    #      :param type: "planar", "axi" (required)
    #      :param precision: 1e-8 (required)
    #      :param depth: depth of the analysis (not mandatory)
    #      :param minangle: sent to the mesh generator to define the minimum angle of the meshing triangles(not mandatory)
    #      :param acsolver: the selected acsolver for the problem (not mandatory) - 0 successive approximation, 1 Newton solver
    #      :param domain: 0 - frequency domain solution, 1 - time domain solution
    #      :param polyord: polynomial order of the element type
    #
    #     The generated lua command has the following role:
    #
    #      miprobdef(frequency,units,type,precision,(depth),(minangle),(acsolver) changes the problem definition.
    #      Set frequency to the desired frequency in Hertz. The units parameter specifies the units used for measuring
    #      length in the problem domain. Valid"units"en-tries are"inches","millimeters","centimeters","mils","meters,
    #      and"micrometers".Set the parameter problem type to"planar"for a 2-D planar problem, or to"axi"for
    #      anaxisymmetric problem. The precision parameter dictates the precision required by the solver.
    #      For example, entering 1E-8 requires the RMS of the residual to be less than 10−8.A fifth parameter,
    #      representing the depth of sthe problem in the into-the-page direction for2-D planar problems, can also also be
    #      specified. A sixth parameter represents the minimumangle constraint sent to the mesh generator, 30 degress is
    #      the usual choice. The acsolver parameter specifies which solver is to be used for AC problems:
    #      0 for successive approximation, 1 for Newton. A seventh parameter specifies the solver type tobe used
    #      for AC problems.
    #     """
    #     self.unit = get_si(unit)
    #     self.field = FemmFields.MAGNETIC
    #     self.domain = domain
    #     self.elemtype = {1: ElementTriP1(),2: ElementTriP2(),3:ElementTriP3(),4:ElementTriP4()}.get(polyord,ElementTriP1())
    #     self.geomtype = type
    #     self.depth = depth*self.unit
    #     #TODO: acsolver, precision. minangle is not compatible with gmsh
    #     self.init_problem(out_file=self.out_file)
    #
    # def heat_problem(
    #         self,
    #         units: LengthUnit,
    #         type,
    #         precision=1e-8,
    #         depth=1,
    #         minangle=30,
    #         prevsoln=None,
    #         timestep=1e-3,
    # ):
    #     """
    #     :param units: "inches", "millimeters", "centimeters", "mils", "meters", "micrometers"
    #     :param type: "planar", "axi",
    #     :param precision: Precision required by the solver. Default value is 1E-8
    #     :param depth: Depth of the problem into the page for 2D problems
    #     :param minangle: Minimum angle constraint sen to the mesh generator
    #     :param prevsoln: Indicates the solution from the previous time step assuming transient time problems
    #     """
    #     self.field = FemmFields.HEAT_FLOW
    #     self.init_problem(out_file=self.out_file)
    #     if type not in {"planar", "axi"}:
    #         raise ValueError(f"Choose either 'planar' or 'axi', not {type}. ")
    #
    #     if not prevsoln:
    #         prevsoln = ""
    #         timestep = 0
    #
    #     cmd = f'hi_probdef("{units.value}", "{type}", {precision}, {depth}, {minangle}, "{prevsoln}", {timestep})'
    #
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def electrostatic_problem(self, units: LengthUnit, type, precision=1e-8, depth=1, minangle=30):
    #     """
    #     :param units: "inches", "millimeters", "centimeters", "mils", "meters", "micrometers"
    #     :param type: "planar", "axi",
    #     :param precision: Precision required by the solver. Default value is 1E-8
    #     :param depth: Depth of the problem into the page for 2D problems
    #     :param minangle: Minimum angle constraint sen to the mesh generator
    #     """
    #     self.field = FemmFields.ELECTROSTATIC
    #     self.init_problem(out_file=self.out_file)
    #
    #     if type not in {"planar", "axi"}:
    #         raise ValueError(f"Choose either 'planar' or 'axi', not {type}. ")
    #
    #     cmd = f'ei_probdef("{units.value}", "{type}", {precision}, {depth}, {minangle})'
    #
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def currentflow_problem(self, units: LengthUnit, type, frequency=0, precision=1e-8, depth=1, minangle=30):
    #
    #     self.field = FemmFields.CURRENT_FLOW
    #     self.init_problem(out_file=self.out_file)
    #
    #     if type not in {"planar", "axi"}:
    #         raise ValueError(f"Choose either 'planar' or 'axi', not {type}. ")
    #
    #     cmd = f'ci_probdef("{units.value}", "{type}", {frequency}, {precision}, {depth}, {minangle})'
    #
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def save_as(self, file_name):
    #     """
    #     To solve the problem with FEMM, you have to save it with the save_as
    #     command.
    #
    #     mi_saveas("filename") saves the file with name "filename". Note if you
    #     use a path you must use two backslashes e.g. "c:\\temp\\myfemmfile.fem
    #     """
    #
    #     file_name = str(Path(file_name).resolve().as_posix())
    #     cmd = Template("${field}_saveas($filename)")
    #     cmd = cmd.substitute(field=self.field.input_to_string(), filename='"' + file_name + '"')
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def load_solution(self):
    #     """Loads  and displays the solution."""
    #     cmd = f"{self.field.input_to_string()}_loadsolution()"
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    #     # post processing commands --- data extraction
    #
    # def line_integral(self, type):
    #     # """
    #     # Calculate the line integral of the defined contour.
    #     #
    #     # Parameter name, values 1, values 2, values 3, values 4
    #     # 0 -- Bn ---  total Bn, avg Bn, - , -
    #     # 1 -- Ht ---  total Ht, avg Ht, -, -
    #     # 2 -- Contour length  --- surface area, - , - , -
    #     # 3 -- Stress Tensor Force --- DC r/x force, DC y/z force, 2x r/x force, 2x y/z force
    #     # 4 -- Stress Tensor Torque --- total (B.n)^2, avg (B.n)^2
    #     # """
    #
    #     cmd = Template(f"{self.field.output_to_string()}_lineintegral($type)")
    #     cmd = cmd.substitute(type=type)
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def block_integral(self, type):
    #     """
    #     Calculate the block integral of the selected blocks.
    #
    #          Type        Definition
    #         ------      ------------
    #          0            AJ
    #          1            A
    #          2            Magnetic Field Energy
    #          3            Hysteresis and/or lamination losses
    #          4            Resistive losses
    #          5            Block cross-section area
    #          6            Total losses
    #          7            Total current
    #          8            Integral of Bx (Br) over the block
    #          9            Integral of By (Bax) over the block
    #          10           Block volume
    #          11           x (or r) part of steady state Lorentz force
    #          12           y (or z) part of stead state Lorentz force
    #          13           x (or r) part of steady state 2x Lorentz force
    #          14           y (or z) part of stead state 2x Lorentz force
    #          15           steady state lorentz torque
    #          16           2×component of Lorentz torque
    #          17           Magnetic field coenergy
    #          18           x (or r) part of steady-state weighted stress tensor force
    #          19           y (or z) part of steady-state weighted stress tensor force
    #          20           x (or r) part of 2×weighted stress tensor force
    #          21           y (or z) part of 2×weighted stress tensor force
    #          22           Steady-state weighted stress tensor torque
    #          23           2×component of weighted stress tensor torque
    #          24           R2(i.e.moment of inertia / density)
    #          25           x (or r) part of 1×weighted stress tensor force
    #          26           y (or z) part of 1×weighted stress tensor force
    #          27           1×component of weighted stress tensor torque
    #          28           x (or r) part of 1×Lorentz force
    #          29           y (or z) part of 1×Lorentz force
    #          30           1×component of Lorentz torque
    #
    #          This function returns one (possibly complex) value,e.g.:volume =
    #          moblockintegral(10)
    #     """
    #
    #     cmd = None
    #
    #     if self.field == FemmFields.MAGNETIC:
    #         cmd = Template("mo_blockintegral($type)")
    #         cmd = cmd.substitute(type=type)
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def get_point_values(self, point: Node):
    #     """
    #     Get the values associated with the point at x,y Return in order
    #
    #     Symbol      Definition
    #     ------      ----------
    #     A           vector potential A or flux φ
    #     B1          flux density Bx if planar, Brif axisymmetric
    #     B2          flux density By if planar, Bzif axisymmetric
    #     Sig         electrical conductivity σ
    #     E           stored energy density
    #     H1          field intensity Hxif planar,Hrif axisymmetric
    #     H2          field intensity Hyif planar,Hzif axisymmetric
    #     Je          eddy current density
    #     Js          source current density
    #     Mu1         relative permeability μxif planar,μrif axisymmetric
    #     Mu2relative permeability μyif planar,μzif axisymmetric
    #     Pe          Power density dissipated through ohmic losses
    #     Ph          Power density dissipated by hysteresis
    #     """
    #
    #     cmd = None
    #     if self.field == FemmFields.MAGNETIC:
    #         cmd = f"A, B1, B2, Sig, E, H1, H2, Je, Js, Mu1, Mu2, Pe, Ph = mo_getpointvalues({point.x}, {point.y})"
    #         self.lua_script.append(cmd)
    #
    #         cmd = "write(file_out, \"\\n Point values \\n\")"
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, Vector potential = \", A ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, Bx = \", B1 ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, By = \", B2 ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Sigma = \", Sig ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, E = \", E ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Hx = \", H1 ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Hy = \", H2 ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Je = \", Je ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Js = \", Js ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Mux = \", Mu1 ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Muy = \", Mu2 ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Pe = \", Pe ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Point x:{0}, y:{1}, Ph = \", Ph ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #
    #     # Symbol Definition
    #     # -----------------
    #     # V Voltage
    #     # Dx x- or r- direction component of displacement
    #     # Dy y- or z- direction component of displacement
    #     # Ex x- or r- direction component of electric field intensity
    #     # Ey y- or z- direction component of electric field intensity
    #     # ex x- or r- direction component of permittivity
    #     # ey y- or z- direction component of permittivity
    #     # nrg electric field energy density
    #     #
    #     if self.field == FemmFields.ELECTROSTATIC:
    #         cmd = f"V, Dx, Dy, Ex, Ey, ex, ey, nrg = eo_getpointvalues({point.x}, {point.y})"
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"\\n Nodal results \\n\")"
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, Voltage = \", V ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, Dx = \", Dx ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, Dy = \", Dy ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, Ex = \", Ex ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, Ey = \", Ey ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, ex = \", ex ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, ey = \", ey ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #         cmd = "write(file_out, \"Node x:{0}, y:{1}, nrg = \", nrg ,\"\\n\")".format(point.x, point.y)
    #         self.lua_script.append(cmd)
    #     return cmd
    #
    # def get_integral_values(self, label_list: list, save_image: bool, variable_name: Enum):
    #     for node in label_list:
    #         self.lua_script.append(f"{self.field.output_to_string()}_selectblock({node.x}, {node.y})")
    #
    #     variable = str(variable_name.name) + "_" + str(self.integral_counter)
    #     self.lua_script.append(
    #         f"{variable} = {self.field.output_to_string()}_blockintegral({variable_name.value})")
    #     self.lua_script.append(f"{self.field.output_to_string()}_clearblock()")
    #
    #     self.lua_script.append(f'write(file_out, "{variable}", " = ", {variable}, "\\n")')
    #
    #     if save_image == "saveimage":
    #         self.lua_script.append(f"{self.field.output_to_string()}_showdensityplot(0, 0, 0.0, 0.1, 'bmag')")
    #         self.lua_script.append(f"{self.field.output_to_string()}_showcontourplot(-1)")
    #         self.lua_script.append(f"{self.field.output_to_string()}_resize(600, 600)")
    #         self.lua_script.append(f"{self.field.output_to_string()}_refreshview()")
    #         self.lua_script.append(f'{self.field.output_to_string()}_save_bitmap(f"{label_list.__str__()}.bmp");')
    #
    # def get_circuit_properties(self, circuit_name, result="current, volt, flux"):
    #     """Used primarily to obtain impedance information associated with circuit properties.
    #     Properties are returned for the circuit property named "circuit".
    #     Three values are returned by the function.
    #
    #     In order, these results are current, volt and flux of the circuit.
    #     """
    #
    #     cmd = None
    #     if self.field == FemmFields.MAGNETIC:
    #         cmd = Template("$result = mo_getcircuitproperties($circuit)")
    #
    #     cmd = cmd.substitute(circuit="'" + circuit_name + "'", result=result)
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    #
    # def write_out_result(self, key, value):
    #     # writes out a key_value pair
    #     cmd = Template("write(file_out, '$key', ', ', $value, \"\\{}\")".format("n"))
    #     cmd = cmd.substitute(key=key, value=value)
    #     self.lua_script.append(cmd)
    #     return cmd
    # def add_point_property(self, prop_name, **kwargs):
    #     """
    #     Adds a new point property with the specified name and attributes.
    #
    #     Attributes by field:
    #     Electrostatics:
    #         - Vp: specified potential Vp (V)
    #         - qp: point charge density qp (C / m)
    #
    #     Magnetics:
    #         - a: specified potential a (Wb / m)
    #         - j: point current j (A)
    #
    #     Heat Flow:
    #         - Tp: specified temperature Tp at the point (K)
    #         - qp: point heat generation (W / m)
    #
    #     Current Flow:
    #         - Vp: specified potential Vp (V)
    #         - qp: point current density qp (A / m)
    #     """
    #     cmd = None
    #
    #     if self.field == FemmFields.ELECTROSTATIC:
    #         Vp = kwargs.get("Vp", 0)
    #         qp = kwargs.get("qp", 0)
    #         cmd = f'ei_addpointprop("{prop_name}", {Vp}, {qp})'
    #
    #     elif self.field == FemmFields.MAGNETIC:
    #         a = kwargs.get("a", 0)
    #         j = kwargs.get("j", 0)
    #         cmd = f'mi_addpointprop("{prop_name}", {a}, {j})'
    #
    #     elif self.field == FemmFields.HEAT_FLOW:
    #         Tp = kwargs.get("Tp", 0)
    #         qp = kwargs.get("qp", 0)
    #         cmd = f'hi_addpointprop("{prop_name}", {Tp}, {qp})'
    #
    #     elif self.field == FemmFields.CURRENT_FLOW:
    #         Vp = kwargs.get("Vp", 0)
    #         qp = kwargs.get("qp", 0)
    #         cmd = f'ci_addpointprop("{prop_name}", {Vp}, {qp})'
    #
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def add_circuit_property(self, circuit_name, i, circuit_type):
    #     """
    #     Adds a new circuit property with the specified name, current, and type.
    #
    #     Parameters:
    #     - circuit_name: name of the magnetic circuit
    #     - i: prescribed current in Amperes
    #     - circuit_type: 0 for a parallel-connected circuit and 1 for a series-connected circuit
    #     """
    #     cmd = f'mi_addcircprop("{circuit_name}",{i},{circuit_type})'
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def close(self, elements=False):
    #
    #     cmd_list = []
    #
    #     if elements:
    #         cmd_list.append("closefile(file_out)")
    #         cmd_list.append("closefile(mesh_file)")
    #
    #     cmd_list.append("closefile(file_out)")
    #     cmd_list.append(f"{self.field.output_to_string()}_close()")
    #     cmd_list.append(f"{self.field.input_to_string()}_close()")
    #     cmd_list.append("quit()")
    #     self.lua_script.extend(cmd_list)
    #
    #     return cmd_list
    #
    #
    # def openFem(self, filename):
    #     """
    #     opens an existing fem file
    #     """
    #     filename = str(Path(filename).resolve().as_posix())
    #     cmd = Template("open($filename)")
    #     cmd = cmd.substitute(filename='"' + filename + '"')
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def load_specific_solution(self, filename=""):
    #     """
    #     Load an already existing solution for the specified .fem file
    #     """
    #     filename = str(Path(filename).resolve().as_posix())
    #     cmd = Template("${field}_loadsolution($filename)")
    #     cmd = cmd.substitute(field=self.field.input_to_string(), filename='"' + filename + '"')
    #     self.lua_script.append(cmd)
    #     return cmd
    #
    # def create_model(self, filename="temp"):
    #     if self.field == FemmFields.MAGNETIC:
    #         filename += ".fem"
    #     elif self.field == FemmFields.ELECTROSTATIC:
    #         filename += ".fee"
    #     elif self.field == FemmFields.CURRENT_FLOW:
    #         filename += ".fec"
    #     elif self.field == FemmFields.HEAT_FLOW:
    #         filename += ".feh"
    #
    #     self.save_as(filename)
    #
    # def make_analysis(self, filename="temp"):
    #
    #     if self.field == FemmFields.MAGNETIC:
    #         filename += ".fem"
    #     elif self.field == FemmFields.ELECTROSTATIC:
    #         filename += ".fee"
    #     elif self.field == FemmFields.CURRENT_FLOW:
    #         filename += ".fec"
    #     elif self.field == FemmFields.HEAT_FLOW:
    #         filename += ".feh"
    #
    #     self.save_as(filename)
    #     self.analyze()
    #     self.load_solution()

Get[FileNameJoin[{DirectoryName[$InputFileName], "flight.wl"}]];

check[name_, value_] := If[!TrueQ[value], Print["Failed ", name, " (", value, ")"]; Exit[1]];

check["drag and turn", FlightStep[{0, 0, 2, 0}, {2, Pi}, 1/2, 1/4] == {0, 5/4, 5/2, Pi/2}];

check["measured velocity", FlightEstimate[{1, 1, 0, 0}, {1, 2}, 1/2] === {1, 2, 2, Pi/2}];
check["stationary heading", FlightEstimate[{1, 1, 0, Pi}, {1, 1}, 1] === {1, 1, 0, Pi}];
check["invalid interval", FlightEstimate[{1, 1, 0, Pi}, {1, 1}, 0] === $Failed];
check["shifted commands", FlightShift[{{{1, 0}}, {{2, 1}}}] === {{{2, 1}}, {{2, 1}}}];

initial = {{0, 0, 0, 0}, {4, 0, 0, 0}};
paths = {{{{4, 0}, {0, 0}}}, {{{5, 0}, {-2, 0}}}};
weights = Array[w, {2, 2}];
assignment = FlightAssignment[initial, paths, weights];
at[matrix_] := assignment /. Thread[Flatten[weights] -> Flatten[matrix]];
check["worst costs", at[{{0, 1}, {1, 0}}] === {5, True}];
check["other permutation", at[IdentityMatrix[2]] === {61, True}];
check["duplicate role", Last[at[{{0, 1}, {0, 1}}]] === False];

config = <|"dt" -> 1, "drag" -> 0, "maxThrust" -> 2, "maxTurn" -> Pi,
           "maxSpeed" -> 3, "separation" -> 1, "effort" -> 1/2|>;
hold = {{{0, 0}, {0, 0}}};
game = FlightProgram[initial, hold, paths, {2, 1}, z, config, {{1, 2, 4}}, {}];
check["worst case", (game /. z -> 5) === {5, True}];
check["second scenario binds", (Last[game] /. z -> 4) === False];
check["graph range", Last[FlightProgram[initial, hold, paths, {2, 1}, 5, config,
                                         {{1, 2, 3}}, {}]] === False];

crossing = {{-1, 0, 2, 0}, {1, 0, 2, Pi}};
check["mid-interval collision", Last[FlightProgram[crossing, hold, paths, {1, 2}, 100,
                                                   config, {}, {}]] === False];
solo = {{{{2, 0}}, {{4, 0}}}};
flight[discs_] := FlightProgram[{{0, 0, 0, 0}}, {{{u, 0}}, {{0, 0}}}, solo, {1}, 0,
                                 config, {}, discs];
check["two-step effort", (flight[{}] /. u -> 2) === {2, True}];
check["disc crossing", (Last[flight[{{{1, 0}, 1/2}}]] /. u -> 2) === False];
trial = FlightProgram[{{0, 0, 1, 0}}, {{{a, omega}}, {{a, 0}}}, solo, {1}, 100,
                      config, {}, {}];
check["turn bound", (Last[trial] /. {a -> 0, omega -> 2 Pi}) === False];
check["speed bound", (Last[trial] /. {a -> 2, omega -> 0}) === False];
check["thrust bound", (Last[trial] /. {a -> -1/2, omega -> 0}) === False];
check["valid commands", (Last[trial] /. {a -> 1, omega -> 0}) === True];
check["invalid roles", FlightProgram[initial, hold, paths, {1, 1}, z, config, {}, {}] === $Failed];
check["invalid link", FlightProgram[initial, hold, paths, {2, 1}, z, config,
                                    {{1, 3, 5}}, {}] === $Failed];
twoPaths = {{{{0, 0}}}, {{{2, 0}}}};
twoPathGame = FlightProgram[{{0, 0, 0, 0}}, {{{a, 0}}}, twoPaths, {1}, z,
                            Append[config, "effort" -> 1/10], {}, {}];
check["Rust one-step minimax", (twoPathGame /. {a -> 1, z -> 1}) === {11/10, True}];
check["tight loss", (Last[twoPathGame] /. {a -> 1, z -> 99/100}) === False];
lowerBound = First[twoPathGame] /. z -> (9 a^2 + 11 (a - 2)^2)/20;
check["minimax lower bound", Expand[lowerBound - 11 (1 + (a - 1)^2)/10] === 0];
Print["Flight reference checks passed"];

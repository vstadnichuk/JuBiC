# Network Instance Parameters

## List of parameters

The component column refers to the four components of an instance: 1 underlying
network, 2 sign of the leader objective, 3 routing problem, 4 decision arcs and
budget.

| Component | Parameter | Values | Default | Meaning |
|---|---|---|---|---|
| 1 | `topology` | `"sioux_falls"`, `"anaheim"`, `"berlin_mitte_center"`, `"friedrichshain_center"`, `"ema"`, or the path of a `*_net.tntp` file | `"sioux_falls"` | bundled base network, or a TNTP network file from [TransportationNetworks](https://github.com/bstabler/TransportationNetworks/) |
| 1 | `layered` | `false`, `true` | `false` | base network, or layer graph with a competitor and an operator layer |
| 1 | `beta` | positive number | `1.0` | follower costs of the decision arcs are rescaled to ``\operatorname{round}(\beta c)`` |
| 2 | `risk` | `"positive"`, `"negative"` | `"positive"` | sign of the leader costs (risk or profit) |
| 2 | `max_risk` | positive integer | `100` | leader costs are drawn from ``1, \dots, \max`` |
| 2 | `risk_arcs` | `"all"`, `"decision"` | `"all"`; layer graph `"decision"` | arcs with a nonzero leader cost |
| 2 | `two_stage` | `false`, `true` | `false` | the leader cost equals the follower cost |
| 3 | `routing` | `"shortest_path"`, `"constrained_shortest_path"` | `"shortest_path"` | routing problem of the followers |
| 3 | `nusers` | positive integer | `1` | number of followers |
| 3 | `max_cost`, `max_weight` | positive integers | `100` | follower costs and weights are drawn from ``1, \dots, \max`` |
| 3 | `alpha` | ``[0, 1]`` | `1.0` | weight bound ``\lceil W^{\min} + \alpha (W^{\max} - W^{\min}) \rceil`` with ``W^{\max} = \lvert V \rvert \cdot`` `max_weight` |
| 3 | `user_parameter_mode` | `"shared"`, `"per_user"` | `"shared"` | one set of arc data for all followers, or one per follower |
| 4 | `decision_arcs` | `"all"` or integer ``k`` | `"all"` | base network: all arcs or ``k`` randomly picked arcs are decision arcs |
| 4 | `construction_cost_min`, `construction_cost_max` | integers | `0` | range of the construction costs of the decision arcs |
| 4 | `availability_budget_count` | integer | none | at most this many decision arcs may be opened |
| 4 | `availability_budget_fraction` | ``[0, 1]`` | none | budget ``\lfloor \text{fraction} \cdot \lvert A \rvert \rfloor`` |
| | `seed` | integer | `0` | random seed |
| | `name` | string | none | prefix of the instance name |

## Example usage

Specify the parameters as a dictionary and pass it to
`generate_network_instance`; missing parameters take their default values:

```julia
include("examples/HNDP/hndp_generator.jl")

hazmat = generate_network_instance(Dict(
    "topology" => "sioux_falls", "nusers" => 2, "seed" => 17,
    "routing" => "constrained_shortest_path", "alpha" => 0.2))
competition = generate_network_instance(Dict(
    "topology" => "sioux_falls", "layered" => true, "risk" => "negative",
    "beta" => 0.8, "nusers" => 2, "availability_budget_count" => 10))
```

A generated instance has the fields `name`, `instance` (the graph, the decision
arcs, the construction costs, the followers, and the budget), and `metadata`
(the parameters and the instance size).

To generate multiple instances with varying parameters, write a configuration:
a list of specifications under `"instances"`, in which any parameter may be a
list of values. Each specification is expanded into all combinations of its
list-valued parameters and the `"parameter_seeds"`:

```json
{
  "parameter_seeds": [0, 1],
  "instances": [
    {"name": "hazmat", "topology": "sioux_falls", "nusers": [10, 20],
     "routing": "constrained_shortest_path", "alpha": [0.2, 0.5]},
    {"name": "competition", "topology": "sioux_falls", "layered": true,
     "risk": "negative", "beta": [0.8, 1.0], "nusers": 10,
     "availability_budget_fraction": 0.5}
  ]
}
```

This configuration describes 12 instances: 2 × 2 × 2 = 8 hazmat instances
(`nusers`, `alpha`, seeds) and 2 × 2 = 4 competition instances (`beta`, seeds).
Generate them all at once, or one by one from their specifications:

```julia
networks = generate_network_instances("config.json")   # the 12 instances
specs = network_instance_specs("config.json")          # the 12 specifications
networks = generate_network_instance.(specs)
```

Both functions also accept the configuration as a dictionary.

You can also save generated instances and load them again:

```julia
write_hndp_generated_networks([hazmat], Dict{String,Any}("folder" => "tmp/instances"))
saved = read_hndp_instance(joinpath("tmp/instances", hazmat.name, "instance.json"))
```

`instance.json` contains the graph, the decision arcs, the budget, the
construction costs, every follower's origin, destination, arc data, and weight
bound, and the metadata.

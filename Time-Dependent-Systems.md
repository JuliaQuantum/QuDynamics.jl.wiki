This page aims at providing insight on time dependent systems that is time dependent Hamiltonian and time dependent collapse operators. There are three new definitions to be added to the ecosystem of QuDynamics for time dependence to work. They are the following : 

* A new type definition 
* Time dependence functions, time dependence Hamiltonians, time dependence collapse operators
* `QuDynamics.operator` for the new type definition

Let's look at an example : 

```julia
# New type, subtype of QuEquation
immutable QuSchrodingerEqTD <: QuEquation{1}
end

# Time dependent functions, there are no collapse operators here, 
# let's include them in the next example 
function fn(H, t)
    expm(H*t)
end

# QuDynamics.operator for the new type 
function QuDynamics.operator(eq::QuSchrodingerEqTD, t)
    fn(sigmax, t)
end
```

Evolving the above time dependent system : 
```julia
qprop = QuPropagator(QuSchrodingerEqTD(), statevec(1, FiniteBasis(2)), 0.:0.1:2*pi, QuExpmV())

# printing the  evolved states psi
for (t, psi) in qprop
    println(t, psi)
end
```
---
Let's look at a more concrete example, involving time dependent hamiltonian and collapse operators :

```julia
# New type, subtype of QuEquation
immutable QuSchrodingerEqTD <: QuEquation{1}
end

# Time dependent functions
function fn(H, t)
    expm(H*t)
end

# QuDynamics.operator for the new type 
function QuDynamics.operator(eq::QuSchrodingerEqTD, t)
    QuDynamics.lindblad_op(fn(sigmax, t), 
end
``` 

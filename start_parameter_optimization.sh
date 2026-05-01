#!/bin/bash

session="Fit"
tmux new-session -d -s $session

index=1
for variant in {1..10}; do

    cr="Variant-$variant"
    
    tmux new-window -t $session:$index -n "$cr"

    tmux send-keys -t "$session:$cr" 'julia' Enter
    tmux send-keys -t "$session:$cr" 'using Pkg; Pkg.activate(".")' Enter
    tmux send-keys -t "$session:$cr" 'include("descent.jl")' Enter
    tmux send-keys -t "$session:$cr" "run_multiple(\"$session\", \"$variant\";)" Enter

    ((index++))
done

# Introduction

In Project 08, we implemented the Viterbi algorithm to find the most probable path through the hidden states of a Hidden Markov Model (HMM). In this project, we build upon our previous implementation by introducing the Forward, Backward and Forward-Backward algorithms.

While the Viterbi algorithm finds the single most probable path, the Forward and Backward algorithms allow us to calculate the probability of an observation sequence by considering all possible hidden state paths. The Forward-Backward algorithm combines the results of these two algorithms to determine the probability of being in each hidden state at each position, given the entire observation sequence.

For this project, we used the example observation sequence (ATGCAA) and probability dictionaries provided in the assignment rather than real genomic data. The example uses two hidden states, E (Exon) and I (Intron), to demonstrate how the algorithms work. However, our implementation is not limited to these two states or DNA sequences, and we tested this using a separate model with different hidden states and observation symbols.

## Implementation

One of the main considerations for this project was how much of our code from Project 08 could be reused. We noticed that the Viterbi and Forward algorithms follow a very similar process, with the main difference being that Viterbi selects the maximum probability while Forward sums the probabilities of all possible paths.

Rather than writing two separate recursion methods, we implemented a shared method that performs either operation depending on the algorithm being used.

Another change we made from Project 08 was moving from dictionaries to NumPy arrays to store our score and backpointer tables. Each row represents a hidden state, and each column represents a position in the observation sequence. We store the hidden states in a fixed order so that we know which state corresponds to each row. Our initial, transition and emission probabilities are still provided as dictionaries.

Similar to Project 08, we continued working with log probabilities to prevent numerical underflow. However, since the Forward and Backward algorithms require summing probabilities rather than selecting the maximum, we introduced the log-sum-exp trick to perform these calculations in log space.

We also incorporated some of the feedback we received from Project 08 by moving our log probability function into the class and improving our validation methods. In addition to checking that probabilities sum to 1, we now check that individual probabilities are within the valid range and that the hidden states and emission symbols are consistent across the probability dictionaries.

We separated model validation from observation validation so that we can validate the probability dictionaries when creating the model and check the observation sequence whenever an algorithm is called.


# Pseudocode
```
testing pull request
CLASS HiddenMarkov
 
    CONSTRUCTOR(init_probs, trans_probs, emit_probs)        # finish what P08 planned
        derive states from the initial-probability keys
        derive alphabet from the emission-dictionary keys
        validate (same checks as the Project 08 pseudocode)
        store log_initial, log_transition, log_emission      # safe_log once, here
 
    METHOD check_observations(observations)                  # moved out of Viterbi
        IF any observation is outside the alphabet
            REPORT an invalid observation
 
    METHOD log_sum_exp(values)
        largest = maximum of values
        IF largest is negative infinity
            RETURN negative infinity
        RETURN largest + log( sum of exp(value - largest) for each value )
 
    METHOD fill_table(observations, combine)                 # shared by Viterbi and Forward
        create score table, one column per position, keyed by state
        create previous-state table, initially NONE
 
        INITIALIZATION
            FOR each state
                score[0][state] = log_initial[state]
                                  + log_emission[state][observations[0]]
 
        RECURSION
            FOR each position t after the first
                FOR each current state
                    candidates = empty
                    FOR each possible preceding state
                        candidates[preceding state] =
                            score[t - 1][preceding state]
                            + log_transition[preceding state][current state]
 
                    IF combine is MAX
                        best = preceding state with the greatest candidate
                        score[t][current state] = candidates[best]
                        previous[t][current state] = best
                    IF combine is SUM
                        score[t][current state] = log_sum_exp(all candidates)
 
                    add log_emission[current state][observations[t]]
                        to score[t][current state]
 
        RETURN score table, previous-state table
 
    METHOD viterbi(observations)
        check_observations
        scores, previous = fill_table(observations, MAX)
        TERMINATION and TRACEBACK exactly as in Project 08
        RETURN path, best log probability                    # return, not print
 
    METHOD forward(observations)
        check_observations
        log_alpha, (ignored) = fill_table(observations, SUM)
 
        TERMINATION
            log_px = log_sum_exp( log_alpha[last][state] for each state )
        RETURN log_alpha, log_px
 
    METHOD backward(observations)
        check_observations
        create log_beta table, one column per position, keyed by state
 
        INITIALIZATION
            FOR each state
                log_beta[last][state] = 0                    # log of 1
 
        RECURSION
            FOR each position t from second-to-last down to the first
                FOR each current state
                    terms = empty
                    FOR each possible next state
                        add to terms:
                            log_transition[current state][next state]
                            + log_emission[next state][observations[t + 1]]
                            + log_beta[t + 1][next state]
                    log_beta[t][current state] = log_sum_exp(terms)
 
        TERMINATION
            log_px = log_sum_exp(
                         log_initial[state]
                         + log_emission[state][observations[0]]
                         + log_beta[0][state]
                         for each state )
        RETURN log_beta, log_px
 
    METHOD forward_backward(observations)
        log_alpha, log_px_forward  = forward(observations)
        log_beta,  log_px_backward = backward(observations)
 
        VALIDATION
            IF log_px_forward is negative infinity
                REPORT that no valid path can produce the observations
            IF |log_px_forward - log_px_backward| > tolerance
                REPORT a forward/backward mismatch
 
        POSTERIORS
            FOR each position t
                FOR each state
                    posterior[t][state] = exp( log_alpha[t][state]
                                               + log_beta[t][state]
                                               - log_px_forward )
                CHECK the posteriors at position t sum approximately to 1
 
        RETURN posterior, log_alpha, log_beta, log_px_forward   

```
# Notebook Usage

The notebook begins with the example observation sequence and the initial, transition and emission probability dictionaries provided in the assignment. These can be replaced with other observation sequences and probability dictionaries without changing the algorithm implementation.

Once the HMM is initialized, the user can run any of the four algorithms:

Viterbi: Returns the most probable hidden state path and its log probability.

Forward: Returns the forward log probability matrix and the log likelihood of the observation sequence.

Backward: Returns the backward log probability matrix and the log likelihood of the observation sequence.

Forward-Backward: Returns the posterior probability matrix, the forward and backward log probability matrices, and the log likelihood of the observation sequence.

Since we chose to work in log space, our forward and backward matrices contain log probabilities, while our posterior matrix contains regular probabilities. We use NumPy arrays where each row represents a hidden state and each column represents a position in the observation sequence. The row order follows the order of the hidden states stored when the model is initialized.

The notebook also includes an example usage section demonstrating all four algorithms, followed by testing and validation sections to check the correctness of our implementation.

# Testing and Validation

We tested each method individually to make sure it produced the expected results. We also tested invalid inputs, empty sequences, single observations and zero probabilities. To make sure our implementation was not limited to the example provided, we tested a separate model with three hidden states and two emission symbols.

## Hand-Calculated Example

We used the first two observations (`AT`) from the example sequence to check our implementation. With two hidden states and two observations, there are four possible paths.

| Path | Calculation | Probability |
|---|---|---|
| EE | 0.6 × 0.3 × 0.8 × 0.3 | 0.0432 |
| EI | 0.6 × 0.3 × 0.2 × 0.1 | 0.0036 |
| IE | 0.4 × 0.1 × 0.3 × 0.3 | 0.0036 |
| II | 0.4 × 0.1 × 0.7 × 0.1 | 0.0028 |

The most probable path is EE with a probability of 0.0432, which is what we expect from the Viterbi algorithm.

Adding the probabilities of all four paths gives us 0.0532, which is what we expect from both the Forward and Backward algorithms.

We used these expected values in our tests. We also checked the posterior probabilities and made sure they sum to 1 at each position.

## Numerical Stability and Tolerance Selection

Although the Forward and Backward algorithms should produce the same likelihood, small differences can occur due to floating-point precision.

To determine an appropriate tolerance, we generated five random DNA sequences at each of four lengths (10, 100, 1000 and 10000). We used a fixed random seed so that our results could be reproduced.

We measured the absolute difference between the Forward and Backward log likelihoods and the maximum difference between the posterior column sums and 1.

| Tolerance | Trials Passed |
|---|---|
| 1e-6 | 20/20 |
| 1e-7 | 20/20 |
| 1e-8 | 20/20 |
| 1e-9 | 15/20 |
| 1e-10 | 15/20 |

We noticed that the numerical errors increased as the sequences became longer. All five sequences of length 10000 failed at tolerances of 1e-9 and 1e-10.

Although 1e-8 worked for all our tested sequences, we chose 1e-6 as our default absolute tolerance to allow some room for numerical errors when working with longer sequences or more complex models.

We kept the tolerance adjustable since we only tested it using one HMM configuration.

# Biological, Computational, Algorithmic Considerations


*Biological*

1. Although our example uses exons and introns as hidden states, our implementation allows us to define different states depending on the biological problem.
2. Unlike Project 08, we can now use posterior probabilities to see how certain or uncertain the model is about each hidden state at a given position.
3. We used synthetic sequences for testing, so we have not yet explored how our implementation performs on real biological data.

*Computational*

1. We switched from dictionaries to NumPy arrays to store our matrices and had to make sure the order of the hidden states remained consistent.
2. Since we were already working with log probabilities in Project 08, we continued working in log space and implemented our own log-sum-exp method to handle the summation of probabilities.
3. During testing, we noticed that floating-point errors increased with sequence length, which helped us decide on an appropriate tolerance.
4. We combined parts of the Viterbi and Forward algorithms into a shared method to reduce repeated code.

*Algorithmic*

1. We had to consider how to handle zero probabilities when performing calculations in log space.
2. We had to decide how our algorithms should behave when given an empty sequence or a sequence that cannot be produced by the model.
3. We wanted to make sure our implementation worked with different numbers of hidden states and emission symbols, rather than only the example provided.
4. We decided to return the forward and backward matrices along with the posterior probabilities so that these values can be reused in Project 10.

# Real-World Applications
*Applications of Forward, Backward and Forward-Backward Algorithm in the Real World* 

The current project reflects how we use these algorithms within Hidden Markov Models from a Bioinformatics perspective. Here are a few real-world examples of its application: 
* Speech Recognition & Audio Processing
* Finance & Economics
* Healthcare & Physiological Monitoring
* Environmental and Hazard Monitoring
# Successes

- *Reusing Code from Project 08:* We were able to build on our previous implementation rather than starting from scratch. We combined the Viterbi and Forward calculations into a shared method, which helped us reduce repeated code.

- *Incorporating Feedback:* We were able to address feedback from Project 08 by improving our validation methods and reorganizing parts of our code. It was nice to see how our implementation improved from one project to the next.

- *Testing and Validation:* We were able to successfully test all four algorithms, including different model configurations and longer observation sequences. Testing each method as we worked also helped us identify issues early.

# Struggles

- *Working in Log Space:* One of our challenges was understanding how to sum probabilities when working in log space. We had to understand why we could not simply add the log probabilities and how the log-sum-exp trick worked.

- *Backward Algorithm:* Working through the observation sequence in reverse took some time to understand, particularly which emission probability to use during recursion and how to calculate the final likelihood.

- *Choosing a Tolerance:* We were initially unsure what tolerance would be appropriate for comparing the Forward and Backward likelihoods. We had to explore how floating-point errors changed with sequence length before deciding on a default tolerance.

# Personal Reflections

## Aamna
One thing I really appreciated about this project was being able to take the feedback we received from Project 08 and actually apply it. We switched to NumPy arrays, improved our validation methods and reorganized parts of our code. Reading through the peer review comments also made me think more about why we made certain programming decisions rather than just whether they worked.

I spent a lot more time on testing in this project than I have in previous projects. I think this came from having a better understanding of the algorithms themselves, which allowed me to go beyond just implementing the functions and think about where our code could fail and how we could test for that. One thing I particularly enjoyed was experimenting with different tolerance values. It was interesting to see that a tolerance that worked perfectly well for shorter sequences was no longer sufficient for longer ones, even though there was nothing wrong with the algorithm.

That being said, I still need quite a bit of help and time to understand what I should be testing and why certain tests are necessary. Working through smaller examples by hand helps me a lot, but this is something I still struggle with and want to get better at. Especially now that AI makes it so easy to generate clean and seemingly correct code, I think being able to understand, test and debug that code is becoming even more important. A small error early on can have a huge impact on our downstream results, and knowing how to catch those errors is a skill I really want to develop.

I feel like I'm slowly getting more comfortable with the process of programming itself. I'm spending less time trying to understand the basic structure of the code and more time thinking about how to improve it, which has been a nice change to notice in myself.

## Graziano

## Kailey
The series of Hidden Markov Model projects have been an interesting experience for me. Reviewing and creating code with open-ended flexibility has been both difficult yet intriguing. Project 08 was a learning curve for us, as there were some aspects that were left open to interpretation and some were not addressed. With the feedback received, we were able to construct a more cohesive Project 09 that utilizes NumPy arrays, expands on the parent class ```HiddenMarkov``` to construct children classes of the algorithms via inheritance, and design more tests for validation. 

The coding aspect for Project 09 is applicable to my independent project for the lab section. A goal I had for myself for the lab section was to learn object-oriented programming, but I am happy I get to practice more. Using inheritance was a small victory for me; however there is much more to explore. A big question is "when to use a certain coding technique over another?" For example, we used multiple classes here, but others could have continueed with one class or imported a python script onto a Jupyter notebook. I believe with time and practice, this question might be answered. 

# Generative AI Appendix
Aamna: I used ChatGPT and Claude to understand and to incorporate peer review feedback, and to review and debug our code. Most of my AI use was for testing: understanding what to test and why, working through small examples, calculating expected values, writing test cases, and designing and interpreting the tolerance experiment. Using both tools gave me different explanations when I was stuck on a concept.

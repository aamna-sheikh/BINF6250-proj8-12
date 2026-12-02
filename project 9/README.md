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

CLASS HiddenMarkov

    CONSTRUCTOR(init_probs, trans_probs, emit_probs)
        derive ordered tuple of states from init_probs keys
        CALL validate_model() on the input dictionaries
        derive ordered tuple of unique alphabet symbols from emit_probs
        build state_idx and symbol_idx lookup maps

        allocate 1D array init_probs[K]
        allocate 2D array trans_probs[K, K]
        allocate 2D array emit_probs[K, M]
        populate arrays from input dictionaries (default missing emissions to 0.0)

        VERIFY each probability vector/row sums to 1.0 (within 1e-9)

    METHOD validate_model()
        VERIFY states is non-empty and matches keys in trans_probs and emit_probs
        VERIFY alphabet is non-empty
        CALL check_probabilities() on initial, transition, and emission distributions

    METHOD check_probabilities(probabilities, name)
        VERIFY every probability is within [0, 1] and sums to 1.0 (within 1e-9)

    HELPER _log(probability)
        RETURN -inf if probability == 0, otherwise ln(probability)

    HELPER _sym(symbol)
        RETURN column index of symbol from symbol_idx

    METHOD check_observations(observations)
        IF observations is empty
            RETURN
        IF any symbol is outside alphabet
            RAISE ValueError

    METHOD log_sum_exp(values)
        largest = maximum of values
        IF largest is -inf
            RETURN -inf
        RETURN largest + ln( sum of exp(value - largest) for each value )

    METHOD fill_table(observations, algorithm)
        CALL check_observations(observations)
        create scores[K, N] filled with -inf
        create previous[K, N] filled with NONE

        IF N == 0
            RETURN scores, previous

        INITIALIZATION
            FOR each state index i
                scores[i, 0] = _log(init_probs[i])
                               + _log(emit_probs[i, _sym(observations[0])])

        RECURSION
            FOR position t from 1 to N - 1
                FOR each current state index j
                    create candidates[K] filled with -inf
                    FOR each preceding state index i
                        candidates[i] = scores[i, t - 1]
                                        + _log(trans_probs[i, j])
                                        + _log(emit_probs[j, _sym(observations[t])])

                    IF algorithm is "viterbi"
                        best_idx = argmax(candidates)
                        scores[j, t] = candidates[best_idx]
                        previous[j, t] = best_idx
                    ELSE IF algorithm is "forward"
                        scores[j, t] = log_sum_exp(candidates)
                    ELSE
                        RAISE ValueError

        RETURN scores, previous


CLASS Viterbi EXTENDS HiddenMarkov

    METHOD viterbi(observations)
        scores, previous = fill_table(observations, "viterbi")
        IF observations is empty
            RETURN empty list, 0.0

        TERMINATION
            final = argmax(scores[:, last])
            best_log = scores[final, last]
            IF best_log is -inf
                RAISE ValueError (no valid path)

        TRACEBACK
            path = [final]
            FOR position t from N - 1 down to 1
                append previous[path[-1], t] to path
            reverse path and map indices back to state names

        RETURN path, best_log


CLASS ForwardBackward EXTENDS HiddenMarkov

    METHOD forward(observations)
        log_alpha, _ = fill_table(observations, "forward")
        IF observations is empty
            RETURN log_alpha, 0.0

        TERMINATION
            log_px = log_sum_exp(log_alpha[:, last])
            IF log_px is -inf
                RAISE ValueError (no valid path)

        RETURN log_alpha, log_px

    METHOD backward(observations)
        CALL check_observations(observations)
        create log_beta[K, N] filled with -inf
        IF N == 0
            RETURN log_beta, 0.0

        INITIALIZATION
            set log_beta[:, last] = 0.0                     # ln(1)

        RECURSION
            FOR position t from N - 2 down to 0
                FOR each current state index i
                    create terms[K] filled with -inf
                    FOR each next state index j
                        terms[j] = _log(trans_probs[i, j])
                                   + _log(emit_probs[j, _sym(observations[t + 1])])
                                   + log_beta[j, t + 1]
                    log_beta[i, t] = log_sum_exp(terms)

        TERMINATION
            create start_terms[K] filled with -inf
            FOR each state index i
                start_terms[i] = _log(init_probs[i])
                                 + _log(emit_probs[i, _sym(observations[0])])
                                 + log_beta[i, 0]
            log_px = log_sum_exp(start_terms)
            IF log_px is -inf
                RAISE ValueError (no valid path)

        RETURN log_beta, log_px

    METHOD forward_backward(observations, tolerance = 1e-6)
        IF tolerance < 0
            RAISE ValueError
        CALL check_observations(observations)

        log_alpha, log_px_forward  = forward(observations)
        log_beta,  log_px_backward = backward(observations)

        VALIDATION
            IF log_px_forward is -inf
                RAISE ValueError (no valid path)
            IF |log_px_forward - log_px_backward| > tolerance
                RAISE ValueError (forward/backward mismatch)

        POSTERIORS
            create posterior[K, N] filled with 0.0
            FOR position t from 0 to N - 1
                FOR each state index i
                    posterior[i, t] = exp( log_alpha[i, t]
                                           + log_beta[i, t]
                                           - log_px_forward )
                VERIFY sum of posterior[:, t] is close to 1.0 (within tolerance)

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

# Questions to Consider

1. Write the Viterbi recurrence from your Project 08 README next to an empty box labeled "Forward." What is the *one* change you expect to make?
The main difference is replacing the maximum operation with a summation. In log space, we replace the maximum operation with log-sum-exp.

2.  Why might an analyst prefer posterior probabilities over a single Viterbi path when annotating, say, exon boundaries?
Posterior probabilities provide a measure of uncertainty at each position in a biological sequence. Viterbi identifies the single most probable hidden state path without indicating the confidence of individual state assignments. This is useful when identifying uncertain exon boundaries.

3. Why does the backward matrix start at 1 rather than 0? What is the probability of observing "nothing more"?
The backward matrix is initialized to 1 because there are no remaining observations to process at the final position. The probability of observing nothing more is 1, which corresponds to 0 in log space.

4. Check the formula for $P(x)$ from the backward matrix against the definitions of $\alpha_t(i)$ and $\beta_t(i)$.
The conditional independence properties of an HMM allow us to multiply the Forward and Backward probabilities to obtain the joint probability of the entire observation sequence and state $i$.

$$
P(x)=\sum_{i=1}^{K}\alpha_t(i)\beta_t(i)
$$

Substituting the initial Forward probability gives:

$$
P(x)=\sum_{i=1}^{K}\pi_i b_i(x_1)\beta_1(i)
$$

This confirms the Backward termination formula.

5. At every position *t*, the posteriors over all states should sum to 1. Why is that a powerful test of your entire implementation?
It is powerfull because the posterior calculation depends on both the Forward and Backward matrices, and also the total observation sequence likelihood. But this test alone doesn't guarantee that the implementation is correct, since some errors may still produe normalize posterior distributions.

6. Return to the question left open in Project 8. Using posteriors, can you now build a small example where the sequence of individually most probable states differs from the Viterbi path? Can the posterior-decoded path even be *impossible* under the model?
Viterbi identifies the most probable complete hidden state sequence, while posterior decoding independently selects the most probable state at each position.

Consider an HMM with initial probabilities:

$$
\pi=[0.40,0.35,0.25]
$$

And transition matrix:

$$
T=
\begin{bmatrix}
0.5 & 0 & 0.5\\
0 & 1 & 0\\
0.4 & 0.6 & 0
\end{bmatrix}
$$

Assuming all states emit $x$ with probability 1, for the sequence $(x,x)$, Viterbi selects $(B,B)$, while posterior decoding selects $(A,B)$. The posterior-decoded path is impossible because the transition probability from $A$ to $B$ is zero.

7. Why does factoring out the largest term make log-sum-exp safe? What goes wrong numerically if you exponentiate the raw log values first?
Factoring out the largest term ensures that the largest exponent is zero and all remaining exponents are non-positive. Exponentiating extremely negative log-probabilities directly may cause numerical underflow. Subtracting the maximum preserves relative contributions and improves numerical stability.

8. If you use scaling, how do you recover $\log P(x)$ from the scale factors?
The original sequence probability can be recovered by multiplying the normalization factors. Taking the logarithm converts the product into a summation:

$$
\log P(x)=\sum_{t=1}^{N}\log c_t
$$

9. Does `numpy` or `scipy` already provide a stable log-sum-exp? Is using it acceptable here?
Yes. Both packages functions that would provide the correct results. I would not use this functions, since we are trying to understand all the steps and how the numeric stability is important to be assimilated.

10. Floating-point addition is not associative: $(a+b)+c$ need not equal $a+(b+c)$ in a computer. Given that, is the statement above reasonable? What tolerance would you actually use, and on what scale (probability or log-probability)?
The statement is reasonable because the Forward and Backward algorithms calculate the same likelihood from opposite directions. Exact equality may fail due to floating-point rounding errors. I would use a tolerance of $10^{-6}$ in log-probability space to avoid issues associated with numerical underflow.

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
The project helped me to understand how to adapt the Viterbi algorithm to implement the Forward, Backward, and Forward-Backward algorithms. I learned that the most probable hidden state sequence is not necessarily the same as the sequence of individually most probable states. It was also useful to understand how numerical underflow can cause computational errors and how different algorithms can share the same dynamic programming structure.

This class made me realize the importance of working together as a group to solve problems. Collaborating with classmates allowed me to gain different perspectives on the same problem, explore alternative approaches, and work toward a solution.

## Kailey
The series of Hidden Markov Model projects have been an interesting experience for me. Reviewing and creating code with open-ended flexibility has been both difficult yet intriguing. Project 08 was a learning curve for us, as there were some aspects that were left open to interpretation and some were not addressed. With the feedback received, we were able to construct a more cohesive Project 09 that utilizes NumPy arrays, expands on the parent class ```HiddenMarkov``` to construct children classes of the algorithms via inheritance, and design more tests for validation. 

The coding aspect for Project 09 is applicable to my independent project for the lab section. A goal I had for myself for the lab section was to learn object-oriented programming, but I am happy I get to practice more. Using inheritance was a small victory for me; however there is much more to explore. A big question is "when to use a certain coding technique over another?" For example, we used multiple classes here, but others could have continueed with one class or imported a python script onto a Jupyter notebook. I believe with time and practice, this question might be answered. 

# Generative AI Appendix

Aamna: I used ChatGPT and Claude to understand and to incorporate peer review feedback, and to review and debug our code. Most of my AI use was for testing: understanding what to test and why, working through small examples, calculating expected values, writing test cases, and designing and interpreting the tolerance experiment. Using both tools gave me different explanations when I was stuck on a concept.

Graziano: Used Claude Opus 5.5 to understand the algorithm concept and request to provide different examples. I also request the help to build the pseudocode.

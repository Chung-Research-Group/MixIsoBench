import { Sheet, Tag } from "../../shared/ui.jsx";

// An explanation of the three thermodynamic consistency conditions and of the tests of screening.
// The full text is docs/guides/thermodynamic-consistency.md in the repository.

const I = ({ children }) => <i className="math-it">{children}</i>;
const q = (n) => <><I>q</I><sub>{n}</sub></>;
const f = (n) => <><I>f</I><sub>{n}</sub></>;
const lnf = (n) => <>ln&nbsp;{f(n)}</>;
const J = (ij) => <><I>J</I><sub>{ij}</sub></>;
const psi = <I>ψ</I>;

// A display equation.
function Eq({ children }) {
  return <p className="guide-eq math">{children}</p>;
}

// A part of the explanation with its heading.
function Part({ title, children }) {
  return (
    <section className="guide-part">
      <h3>{title}</h3>
      {children}
    </section>
  );
}

// One test of screening: its name, whether it is on at first, and what it does.
function Test({ name, state, children }) {
  return (
    <div className="guide-test">
      <dt>
        {name}
        <Tag>{state}</Tag>
      </dt>
      <dd>{children}</dd>
    </div>
  );
}

export default function ConsistencySheet({ repository, onClose }) {
  return (
    <Sheet id="consistency-guide" title="Thermodynamic consistency of the models" onClose={onClose}>
      <div className="guide consistency">
        <p className="guide-lead">
          A mixture model gives two loadings, {q(1)}({f(1)}, {f(2)}) and {q(2)}({f(1)}, {f(2)}). Thermodynamics sets conditions that every equilibrium model must obey. The conditions need no mixture data, so screening can test them with the pure-component isotherms only.
        </p>

        <Part title="The spreading pressure">
          <p>
            The adsorbed molecules form a phase on the surface. In this phase the spreading pressure has the function that the pressure has in a gas. MixIsoBench uses the reduced spreading pressure {psi} (mol/kg). For one gas, {psi} is the area under the isotherm plotted against ln&nbsp;<I>f</I>:
          </p>
          <Eq>{psi}(<I>f</I>) = ∫ <I>q</I>&thinsp;d&thinsp;ln&nbsp;<I>f</I></Eq>
          <p>IAST uses this integral. For a binary mixture at constant temperature, the Gibbs adsorption equation has one term for each gas:</p>
          <Eq>d{psi} = {q(1)}&thinsp;d&thinsp;{lnf(1)} + {q(2)}&thinsp;d&thinsp;{lnf(2)}</Eq>
          <p>
            Thus each loading is a derivative of one function, {q(1)} = ∂{psi}/∂{lnf(1)} and {q(2)} = ∂{psi}/∂{lnf(2)}. A model that comes from one function {psi}, or from a grand potential or a partition function, obeys the three conditions below. A model that gives {q(1)} and {q(2)} as two separate equations does not always obey them.
          </p>
        </Part>

        <Part title="1. Pure-component limits">
          <p>
            If gas 2 is absent, {q(2)} = 0 and {q(1)} is the pure-component isotherm of gas 1. The test suite checks this for each workflow. The Screening view gives the NRMSE of the pure-component fit: the workflow at <I>y</I><sub>1</sub> = 0 and 1 against the pure-component data.
          </p>
        </Part>

        <Part title="2. A symmetric Jacobian matrix">
          <p>The Jacobian matrix tells how the loadings change when the fugacities change:</p>
          <Eq>{J("ij")} = ∂<I>q</I><sub><I>i</I></sub>/∂&thinsp;ln&nbsp;<I>f</I><sub><I>j</I></sub></Eq>
          <p>
            Each element is a second derivative of {psi}, and the order of two derivatives does not change the result. Thus {J(12)} = {J(21)}: when the fugacity of gas 2 increases by a small fraction, {q(1)} changes by the same amount as {q(2)} changes when the fugacity of gas 1 increases by the same fraction.
          </p>
          <p>
            <b>Example.</b> The extended Langmuir model, {q(1)} = <I>q</I><sub>s,1</sub><I>b</I><sub>1</sub>{f(1)}/(1 + <I>b</I><sub>1</sub>{f(1)} + <I>b</I><sub>2</sub>{f(2)}) and the same for gas 2, gives {J(12)}/{J(21)} = <I>q</I><sub>s,1</sub>/<I>q</I><sub>s,2</sub>. It is symmetric only if the two gases have the same capacity. <code>EL_free</code> fits each gas alone and gets two capacities. <code>EL_common</code> fits one capacity. For the competitive Sips form the condition is <I>q</I><sub>s,1</sub>/<I>n</I><sub>1</sub> = <I>q</I><sub>s,2</sub>/<I>n</I><sub>2</sub>, the fitting procedure <i>consistent</i> of the composer.
          </p>
          <p>
            If {J(12)} ≠ {J(21)}, no function {psi} gives the two loadings, and the spreading pressure of a mixture depends on the path to the state. For the extended Langmuir model with <I>b</I><sub>1</sub> = <I>b</I><sub>2</sub> = 1&nbsp;bar⁻¹, <I>q</I><sub>s,1</sub> = 2 and <I>q</I><sub>s,2</sub> = 1&nbsp;mol/kg, the integral of d{psi} to {f(1)} = {f(2)} = 1&nbsp;bar gives 1.792&nbsp;mol/kg if {f(1)} increases first and 1.504&nbsp;mol/kg if {f(2)} increases first.
          </p>
        </Part>

        <Part title="3. A stable adsorbed phase">
          <p>
            In a stable phase, {psi} is a convex function of {lnf(1)} and {lnf(2)}, so <I>J</I> has no negative eigenvalue. Then a loading does not decrease when the fugacity of its own gas increases, and {J(11)}{J(22)} ≥ {J(12)}{J(21)}. A negative eigenvalue describes an adsorbed phase that can split into two phases.
          </p>
        </Part>

        <Part title="The tests of screening">
          <dl className="guide-tests">
            <Test name="Stability test" state="always on">
              The calculation fails at a grid point, the workflow gives no value at any grid point, or the smallest eigenvalue of (<I>J</I> + <I>J</I><sup>T</sup>)/2 is less than −10⁻⁴ of the largest |{J("ij")}| at a tested grid point. The workflow is excluded.
            </Test>
            <Test name="Symmetry test" state="off by default">
              <I>D</I> = |{J(12)} − {J(21)}| / max |{J("ij")}| is more than 10⁻³ at a tested grid point. On the Screening view, the column <b>Not symmetric</b> (with <b>All columns</b> on) counts these grid points. With <b>Exclude a workflow that fails the symmetry test</b> in <b>Limits</b> on the Screening view, the workflow is excluded. The stability test uses only the symmetric part of <I>J</I>, so it does not find this.
            </Test>
            <Test name="NRMSE limit of the pure-component fit" state="off by default">
              With <b>Exclude a workflow above the NRMSE limit</b> in <b>Limits</b> on the Screening view, a workflow whose pure-component limit is far from the pure-component data is excluded.
            </Test>
          </dl>
          <p>
            The page calculates <I>J</I> by central differences, with a step of ±0.001 in ln&nbsp;<I>f</I>, at every second grid point. On the CALF-20 example the symmetric workflows give <I>D</I> &lt; 10⁻⁷ and the others <I>D</I> &gt; 10⁻². A workflow can still fail between the grid points or outside the grid.
          </p>
        </Part>

        <Part title="Consistency is not accuracy">
          <p>
            IAST obeys all three conditions and can still be far from measured loadings: on CALF-20 it gave N<sub>2</sub> loadings too low by a factor of approximately 2. Some workflows that fail the symmetry test are close to the measured loadings. Use the symmetry test when a later calculation needs the spreading pressure or the free energy of the adsorbed phase. Compare the results with and without the symmetry test to see how much the inconsistent workflows change your result.
          </p>
        </Part>

        <p className="footnote">
          Background, derivations and the results on three data sets:{" "}
          <a href={`${repository}/blob/main/docs/guides/thermodynamic-consistency.md`} target="_blank" rel="noopener noreferrer">Thermodynamic consistency of mixture models</a>. Gibbs adsorption equation and spreading pressure: Myers and Prausnitz, AIChE J. 11, 121 (1965).
        </p>
      </div>
    </Sheet>
  );
}

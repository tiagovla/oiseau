// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import assert from 'node:assert/strict';
import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import test from 'node:test';
import { loadDocs } from '../src/docs.ts';

const index = `<?xml version="1.0"?>
<doxygenindex>
  <compound refid="classAlpha" kind="class">
    <name>Alpha</name>
    <member refid="classAlpha_1run" kind="function"><name>run</name></member>
    <member refid="classAlpha_1Mode" kind="enum"><name>Mode</name></member>
  </compound>
  <compound refid="structBeta" kind="struct"><name>Beta</name></compound>
</doxygenindex>`;

const codeTokens = [
  '<highlight class="keywordflow">return</highlight>',
  '<highlight class="normal"><sp/>Field{</highlight>',
  '<highlight class="stringliteral">"&lt;Ez&gt;"</highlight>',
  '<highlight class="normal">};</highlight>',
].join('');

const alpha = `<?xml version="1.0"?>
<doxygen>
  <compounddef id="classAlpha" kind="class">
    <compoundname>Alpha</compoundname>
    <briefdescription><para>Does <bold>work</bold>.</para></briefdescription>
    <detaileddescription>
      <para>See <ref refid="structBeta" kindref="compound">Beta</ref>.</para>
      <para>
        <ref refid="classAlpha_1run" kindref="member">run</ref>
        <ulink url="javascript:alert(1)">unsafe</ulink> &lt;script&gt;
      </para>
      <para><ulink url="beta.hpp">header</ulink></para>
      <para><ulink url="../../outside">outside</ulink></para>
      <sect1 id="details"><title>Details</title><para>Useful.</para></sect1>
    </detaileddescription>
    <sectiondef kind="public-func">
      <memberdef kind="function" id="classAlpha_1run">
        <type>int</type>
        <name>run</name>
        <argsstring>(int count)</argsstring>
        <param><type>int</type><declname>count</declname></param>
        <briefdescription><para>Runs it.</para></briefdescription>
        <detaileddescription>
          <para>Run <computeroutput>fast</computeroutput>.</para>
          <para>
            <parameterlist kind="param">
              <parameteritem>
                <parameternamelist><parametername>count</parametername></parameternamelist>
                <parameterdescription><para>How many.</para></parameterdescription>
              </parameteritem>
            </parameterlist>
          </para>
          <simplesect kind="return"><para>The result.</para></simplesect>
          <programlisting filename=".cpp">
            <codeline>${codeTokens}</codeline>
          </programlisting>
        </detaileddescription>
        <location file="include/alpha.hpp" line="10" bodyfile="include/alpha.hpp" bodystart="11" bodyend="15" />
      </memberdef>
      <memberdef kind="enum" id="classAlpha_1Mode">
        <type />
        <name>Mode</name>
        <briefdescription />
        <detaileddescription />
        <enumvalue id="classAlpha_1Mode_1a">
          <name>Ready</name>
          <briefdescription><para>Ready state.</para></briefdescription>
          <detaileddescription />
        </enumvalue>
      </memberdef>
    </sectiondef>
    <location file="include/alpha.hpp" line="1" bodyfile="include/alpha.hpp" bodystart="1" bodyend="20" />
  </compounddef>
</doxygen>`;

const beta = `<?xml version="1.0"?>
<doxygen>
  <compounddef id="structBeta" kind="struct">
    <compoundname>Beta</compoundname>
    <briefdescription><para>Target.</para></briefdescription>
    <detaileddescription />
    <location file="include/beta.hpp" line="1" />
  </compounddef>
</doxygen>`;

function fixture(files: Record<string, string>) {
  const directory = mkdtempSync(join(tmpdir(), 'oiseau-docs-'));
  writeFileSync(join(directory, 'index.xml'), index);
  for (const [name, content] of Object.entries(files))
    writeFileSync(join(directory, name), content);
  return directory;
}

test('loads Doxygen compounds, members, rendered docs, links and source locations', () => {
  const directory = fixture({
    'classAlpha.xml': alpha,
    'structBeta.xml': beta,
  });
  try {
    const docs = loadDocs(directory, '/guide/');
    const compound = docs.find((doc) => doc.id === 'classAlpha')!;
    assert.equal(docs.length, 2);
    assert.equal(compound.members.length, 2);
    assert.deepEqual(
      compound.related.map((item) => item.name),
      ['Beta']
    );
    assert.equal(compound.name, 'Alpha');
    assert.ok(
      compound.description.includes(
        'href="/guide/docs/classAlpha/#classAlpha_1run"'
      )
    );
    assert.doesNotMatch(compound.description, /javascript:|<script>/);
    assert.ok(
      compound.description.includes(
        'href="https://github.com/tiagovla/oiseau/blob/master/include/beta.hpp"'
      )
    );
    assert.doesNotMatch(compound.description, /href="[^"]*outside/);
    assert.match(compound.description, /&lt;script&gt;/);
    assert.match(compound.brief, /<strong>work<\/strong>/);
    assert.match(compound.description, /href="\/guide\/docs\/structBeta\//);
    assert.match(compound.description, /<section id="details">/);
    assert.equal(compound.file, 'include/alpha.hpp');
    assert.equal(compound.line, 1);

    const run = compound.members.find((member) => member.name === 'run')!;
    assert.equal(run.signature, 'int run(int count)');
    assert.equal(run.file, 'include/alpha.hpp');
    assert.equal(run.line, 11);
    assert.match(run.description, /<code>fast<\/code>/);
    assert.match(run.description, /<code>count<\/code>/);
    assert.match(run.description, /How many\./);
    assert.ok(run.description.includes('<oiseau-code data-label="C++">'));
    assert.ok(
      run.description.includes(
        '<span class="keyword">return</span> <span class="keyword">Field</span>'
      )
    );
    assert.ok(
      run.description.includes(
        '<span class="literal">&quot;&lt;Ez&gt;&quot;</span>'
      )
    );
    assert.match(run.description, /The result\./);

    const mode = compound.members.find((member) => member.name === 'Mode')!;
    assert.match(mode.description, /id="classAlpha_1Mode_1a"/);
    assert.match(mode.description, /Ready state\./);
  } finally {
    rmSync(directory, { recursive: true, force: true });
  }
});

test('throws when an indexed compound file is missing its compounddef', () => {
  const directory = fixture({ 'classAlpha.xml': '<doxygen/>' });
  try {
    assert.throws(() => loadDocs(directory), /classAlpha\.xml.*compounddef/i);
  } finally {
    rmSync(directory, { recursive: true, force: true });
  }
});

test('omits anonymous namespaces from pages and related links', () => {
  const directory = fixture({
    'index.xml': `<doxygenindex>
      <compound refid="global" kind="namespace"><name>@123</name></compound>
      <compound refid="nested" kind="namespace"><name>oiseau::@456</name></compound>
      <compound refid="named" kind="namespace"><name>oiseau</name></compound>
    </doxygenindex>`,
    'named.xml': `<doxygen><compounddef id="named" kind="namespace">
      <compoundname>oiseau</compoundname>
      <innernamespace refid="nested">oiseau::@456</innernamespace>
    </compounddef></doxygen>`,
  });
  try {
    const docs = loadDocs(directory);
    assert.deepEqual(
      docs.map((doc) => doc.name),
      ['oiseau']
    );
    assert.deepEqual(docs[0].related, []);
  } finally {
    rmSync(directory, { recursive: true, force: true });
  }
});

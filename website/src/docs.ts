// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

import { readFileSync } from 'node:fs';
import { posix, resolve } from 'node:path';
import { XMLParser } from 'fast-xml-parser';
import katex from 'katex';

interface SymbolLink {
  id: string;
  kind: string;
  name: string;
}

interface DocumentedSymbol extends SymbolLink {
  signature: string;
  brief: string;
  description: string;
  file?: string;
  line?: number;
}

export interface Member extends DocumentedSymbol {
  section: string;
}

export interface Compound extends DocumentedSymbol {
  members: Member[];
  related: SymbolLink[];
}

type XmlNode = Record<string, unknown>;
const parser = new XMLParser({
  preserveOrder: true,
  ignoreAttributes: false,
  attributeNamePrefix: '',
  textNodeName: '#text',
  trimValues: false,
  parseTagValue: false,
});
const entities: Record<string, string> = {
  '&': '&amp;',
  '<': '&lt;',
  '>': '&gt;',
  '"': '&quot;',
  "'": '&#39;',
};

function escapeHtml(value: string): string {
  return value.replace(/[&<>"']/g, (char) => entities[char]);
}

// Ordered XML keeps attributes on the wrapper, alongside the tag's child array.
function content(node: XmlNode): XmlNode[] {
  return (Object.values(node).find(Array.isArray) ?? []) as XmlNode[];
}

function children(node: XmlNode, tag: string): XmlNode[] {
  return content(node).filter((child) => Array.isArray(child[tag]));
}

function attrs(node: XmlNode): Record<string, string> {
  return (node[':@'] ?? {}) as Record<string, string>;
}

function text(node: XmlNode): string {
  if ('sp' in node) return ' ';
  return typeof node['#text'] === 'string'
    ? node['#text']
    : content(node).map(text).join('');
}

function field(node: XmlNode, tag: string): string {
  return children(node, tag).map(text).join('').trim();
}

function location(node: XmlNode): { file?: string; line?: number } {
  const attributes = attrs(children(node, 'location')[0] ?? {});
  const path = attributes.bodyfile ?? attributes.file;
  const file = path?.match(/(?:^|\/)((?:include|src|doc)\/.*)$/)?.[1];
  const line = Number(attributes.bodystart ?? attributes.line);
  return { file, line: line > 0 ? line : undefined };
}

function signature(node: XmlNode): string {
  const kind = attrs(node).kind;
  const name = field(node, 'name');
  const type = field(node, 'type');
  const compound = field(node, 'compoundname');
  if (['dir', 'file', 'page', 'group'].includes(kind)) return '';
  if (kind === 'concept' && field(node, 'initializer'))
    return field(node, 'initializer');
  if (kind === 'define') {
    const args = children(node, 'param').map((param) =>
      field(param, 'defname')
    );
    const parameters = args.length ? `(${args.join(', ')})` : '';
    return `#define ${name}${parameters} ${field(node, 'initializer')}`.trim();
  }
  if (kind === 'enum') {
    const keyword = attrs(node).strong === 'yes' ? 'enum class' : 'enum';
    return `${keyword} ${name}${type ? ' : ' + type : ''}`;
  }

  const params = children(node, 'templateparamlist')
    .flatMap((list) => children(list, 'param'))
    .map((param) => {
      const value = field(param, 'defval');
      return [
        field(param, 'type'),
        field(param, 'declname'),
        value && '= ' + value,
      ]
        .filter(Boolean)
        .join(' ');
    });
  const prefix = params.length ? `template <${params.join(', ')}>\n` : '';
  if (compound) return prefix + kind + ' ' + compound;
  if (kind === 'typedef') return prefix + `using ${name} = ${type}`;
  const modifiers = ['static', 'explicit', 'constexpr'].filter(
    (flag) => attrs(node)[flag] === 'yes'
  );
  return (
    prefix +
    [...modifiers, type, name].filter(Boolean).join(' ') +
    field(node, 'argsstring')
  );
}

const tags: Record<string, string> = {
  bold: 'strong',
  emphasis: 'em',
  computeroutput: 'code',
  itemizedlist: 'ul',
  orderedlist: 'ol',
  listitem: 'li',
  title: 'h4',
  blockquote: 'blockquote',
  subscript: 'sub',
  superscript: 'sup',
  verbatim: 'pre',
  table: 'table',
  row: 'tr',
};

function renderListing(listing: XmlNode): string {
  const file = attrs(listing).filename ?? '';
  let language = 'Text';
  if (file.endsWith('.cpp')) language = 'C++';
  if (file.endsWith('.sh')) language = 'Shell';

  function renderToken(token: XmlNode): string {
    const kind = attrs(token).class ?? '';
    const value = escapeHtml(text(token));
    if (kind.startsWith('keyword') || kind === 'preprocessor')
      return `<span class="keyword">${value}</span>`;
    if (kind.endsWith('literal'))
      return `<span class="literal">${value}</span>`;
    if (kind === 'comment') return `<span class="comment">${value}</span>`;
    if (language === 'C++' && kind === 'normal') {
      return value.replace(
        /\b(?:[A-Z]\w*|[a-z_]\w*(?=\())\b/g,
        '<span class="keyword">$&</span>'
      );
    }
    return value;
  }

  const lines = children(listing, 'codeline').map((line) =>
    content(line).map(renderToken).join('')
  );
  return `<oiseau-code data-label="${language}"><pre><code>${lines.join('\n')}</code></pre></oiseau-code>`;
}

const parameterTitles: Record<string, string> = {
  exception: 'Exceptions',
  templateparam: 'Template parameters',
  retval: 'Return values',
};

const blockTags = [
  'itemizedlist',
  'orderedlist',
  'simplesect',
  'parameterlist',
  'programlisting',
  'table',
  'verbatim',
  'blockquote',
];

function resolveLink(rawUrl = '', sourceFile?: string) {
  const url = rawUrl.trim();
  if (/^(https?:\/\/|mailto:|#)/i.test(url)) return url;
  if (!sourceFile || /[:\\\x00-\x1f]/.test(url) || url.startsWith('/')) return;

  const directory = sourceFile.endsWith('/')
    ? sourceFile
    : posix.dirname(sourceFile);
  const path = posix.join(directory, url);
  if (path === '..' || path.startsWith('../')) return;
  return 'https://github.com/tiagovla/oiseau/blob/master/' + path;
}

function renderDescription(
  node: XmlNode,
  owners: Map<string, SymbolLink>,
  base: string,
  sourceFile?: string
) {
  function render(part: XmlNode): string {
    const tag = Object.keys(part).find((key) => key !== ':@')!;
    const attributes = attrs(part);
    const nodes = content(part);
    if (tag === '#text') return escapeHtml(text(part));
    if (tag === 'sp') return ' ';
    if (tag === 'linebreak') return '<br>';
    if (tag === 'ndash') return '–';
    if (tag === 'mdash') return '—';
    if (tag === 'programlisting') return renderListing(part);
    if (tag === 'formula') {
      const latex = text(part).replace(/^\$\$?|\$\$?$/g, '');
      return katex.renderToString(latex, { throwOnError: false });
    }
    if (tag === 'parameterlist') {
      const title = parameterTitles[attributes.kind] ?? 'Parameters';
      const rows = children(part, 'parameteritem').map((item) => {
        const names = children(item, 'parameternamelist').flatMap((list) =>
          children(list, 'parametername')
        );
        const description = children(item, 'parameterdescription')
          .map(render)
          .join('');
        return `<dt><code>${names.map(render).join(', ')}</code></dt><dd>${description}</dd>`;
      });
      return `<section class="doc-parameters"><h4>${title}</h4><dl>${rows.join('')}</dl></section>`;
    }
    if (tag === 'para') {
      // Doxygen paragraphs can contain block elements that HTML paragraphs cannot.
      let html = '';
      let inline = '';
      for (const child of nodes) {
        if (blockTags.some((key) => key in child)) {
          if (inline.trim()) html += `<p>${inline}</p>`;
          html += render(child);
          inline = '';
        } else inline += render(child);
      }
      return html + (inline.trim() ? `<p>${inline}</p>` : '');
    }
    const body = nodes.map(render).join('');
    if (tag === 'ref') {
      const { refid } = attributes;
      const owner = owners.get(refid);
      if (!owner) return body;
      const path =
        owner.id === 'indexpage' ? '' : encodeURIComponent(owner.id) + '/';
      const hash = owner.id === refid ? '' : '#' + encodeURIComponent(refid);
      return `<a href="${escapeHtml(base)}docs/${path}${hash}">${body}</a>`;
    }
    if (tag === 'ulink') {
      const url = resolveLink(attributes.url, sourceFile);
      return url ? `<a href="${escapeHtml(url)}">${body}</a>` : body;
    }
    if (tag === 'simplesect') {
      const kind = attributes.kind || 'note';
      const title =
        kind === 'return' ? 'Returns' : kind[0].toUpperCase() + kind.slice(1);
      return `<section><h4>${escapeHtml(title)}</h4>${body}</section>`;
    }
    if (/^sect[1-6]$/.test(tag) || tag === 'heading') {
      const id = attributes.id ? ` id="${escapeHtml(attributes.id)}"` : '';
      const element = tag === 'heading' ? 'h4' : 'section';
      return `<${element}${id}>${body}</${element}>`;
    }
    if (tag === 'entry') {
      const cell = attributes.thead === 'yes' ? 'th' : 'td';
      return `<${cell}>${body}</${cell}>`;
    }
    const element = Object.hasOwn(tags, tag) && tags[tag];
    return element ? `<${element}>${body}</${element}>` : body;
  }

  function description(part: XmlNode, tag: string) {
    return children(part, tag).map(render).join('').trim();
  }

  let details = description(node, 'detaileddescription');
  for (const value of children(node, 'enumvalue')) {
    const id = escapeHtml(attrs(value).id);
    const label = [field(value, 'name'), field(value, 'initializer')]
      .filter(Boolean)
      .join(' ');
    const brief = description(value, 'briefdescription');
    const body = description(value, 'detaileddescription');
    details += `<div id="${id}" class="enum-value"><code>${escapeHtml(label)}</code>${brief}${body}</div>`;
  }
  return { brief: description(node, 'briefdescription'), description: details };
}

const referenceTags = [
  'ref',
  'innerclass',
  'innernamespace',
  'innerfile',
  'innerdir',
  'innerconcept',
  'basecompoundref',
  'derivedcompoundref',
];

function relatedSymbols(
  node: XmlNode,
  currentId: string,
  owners: Map<string, SymbolLink>
) {
  const related = new Set<SymbolLink>();

  function visit(part: XmlNode) {
    if (referenceTags.some((tag) => tag in part)) {
      const owner = owners.get(attrs(part).refid);
      if (owner && owner.id !== currentId && owner.id !== 'indexpage') {
        related.add(owner);
      }
    }
    content(part).forEach(visit);
  }

  visit(node);
  return [...related];
}

export function loadDocs(directory?: string, base = '/'): Compound[] {
  if (!directory) return [];
  base = base.replace(/\/?$/, '/');

  function read(id: string, root: string) {
    if (!id || /[/\\]/.test(id)) throw new Error('Invalid Doxygen refid');
    const xml = parser.parse(
      readFileSync(resolve(directory!, id + '.xml'), 'utf8'),
      true
    ) as XmlNode[];
    const node = xml.find((item) => Array.isArray(item[root]));
    if (!node) throw new Error(`Missing ${root} in ${id}.xml`);
    return node;
  }

  const owners = new Map<string, SymbolLink>();
  const entries = children(read('index', 'doxygenindex'), 'compound');
  if (!entries.length) throw new Error('Empty Doxygen index');
  // Doxygen gives anonymous namespaces synthetic names such as oiseau::@123.
  const visible = entries.filter(
    (entry) =>
      attrs(entry).kind !== 'namespace' ||
      !/(?:^|::)@\d+(?:::|$)/.test(field(entry, 'name'))
  );
  // Collect every target first so descriptions can link to later entries.
  const docs = visible.map((entry) => {
    const id = attrs(entry).refid;
    const node = children(read(id, 'doxygen'), 'compounddef')[0];
    if (!node || attrs(node).id !== id)
      throw new Error(`${id}.xml has no matching compounddef`);
    const info = {
      id,
      name: field(node, 'compoundname'),
      kind: attrs(node).kind,
    };
    owners.set(id, info);
    for (const member of children(entry, 'member')) {
      owners.set(attrs(member).refid, info);
    }
    return { node, info };
  });

  return docs.map(({ node, info }) => {
    const source = location(node);
    const describe = (part: XmlNode) =>
      renderDescription(part, owners, base, source.file);
    const members: Member[] = [];
    for (const section of children(node, 'sectiondef')) {
      for (const member of children(section, 'memberdef')) {
        members.push({
          id: attrs(member).id,
          kind: attrs(member).kind,
          section: attrs(section).kind,
          name: field(member, 'name'),
          signature: signature(member),
          ...describe(member),
          ...location(member),
        });
      }
    }

    return {
      ...info,
      ...describe(node),
      ...source,
      signature: signature(node),
      members,
      related: relatedSymbols(node, info.id, owners),
    };
  });
}

export const compounds = loadDocs(
  process.env.OISEAU_DOCS_DIR,
  process.env.OISEAU_SITE_BASE
);

"""Sample library updates must be local, explicit, conflict-aware and atomic."""
import base64
import io
import json
import os
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

from cuttag_web import sample_import, sample_library
from cuttag_web.server import Workbench


def workbook(extra='', link='worksheets/sheet3.xml', shared=True):
    """Minimal workbook, deliberately referencing a non-default worksheet and omitting a cell."""
    data = io.BytesIO()
    with zipfile.ZipFile(data, 'w', compression=zipfile.ZIP_DEFLATED) as book:
        book.writestr('xl/workbook.xml', '<workbook xmlns:r="urn:rel"><sheets><sheet name="S" r:id="sh"/>'
                      '<sheet name="Other" r:id="another"/></sheets></workbook>')
        book.writestr('xl/_rels/workbook.xml.rels',
                      f'<rels><item Id="another" Target="worksheets/sheet1.xml"/><item Id="sh" Target="{link}"/></rels>')
        book.writestr('xl/worksheets/sheet1.xml', '<worksheet/>')
        if shared:
            book.writestr('xl/sharedStrings.xml', '<sst><si><t>测序样本名</t></si></sst>')
        book.writestr('xl/worksheets/sheet3.xml', '<worksheet xmlns="urn:sheet"><sheetData><row>'
                      '<c t="s" r="A1"><v>0</v></c><c t="inlineStr" r="B1"><is><t>角色</t></is></c>'
                      '<c t="inlineStr" r="C1"><is><t>批次</t></is></c>'
                      '<c t="inlineStr" r="D1"><is><t>靶点</t></is></c></row>'
                      '<row><c t="inlineStr" r="A2"><is><t>Example</t></is></c>'
                      '<c t="inlineStr" r="C2"><is><t>E101</t></is></c>'
                      '<c t="inlineStr" r="D2"><is><r><t>H3</t></r><r><t>K4</t></r></is></c>'
                      + extra + '</row></sheetData></worksheet>')
    return {'file': base64.b64encode(data.getvalue()).decode()}


class SampleImportTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.work = Workbench(self.root)
        self.path = self.root / '.local/experiment_catalog.json'
        self.sample = {'sample': {'sample_id': 'Sample-1', 'batch': 'E100', 'target': 'H3K4',
                                  'group': 'G1', 'biological_replicate': 'R1', 'alias': '实验一'}}

    def preview(self, source):
        return sample_import.import_samples(self.work, {'source': source})

    def apply(self, source, previous=None, confirmed=True):
        preview = previous or self.preview(source)
        return sample_import.import_samples(self.work, {'source': source, 'confirmed': confirmed,
                                            'revision': preview['revision']}, apply=True)

    def test_import_and_updates_do_not_start_runs_or_confirm_group_or_pairing(self):
        csv = ('测序名,批次,靶点,角色,分组,独立来源,拟配对IgG,FASTQ目录,处理条件\n'
               'Sample-1,E100,H3K4,目标,G1,R1,Ctrl1,/study/E100-raw,"a,b"\n'
               'Ctrl1,E101,,IgG,,,,/study/E101-control,')
        source = {'file': base64.b64encode(csv.encode('utf-8-sig')).decode()}
        first = self.preview(source)
        self.assertFalse(self.path.exists())
        with self.assertRaisesRegex(ValueError, '确认'):
            self.apply(source, first, False)
        self.assertFalse(self.path.exists())
        self.assertEqual([c['action'] for c in self.apply(source, first)['changes']], ['add', 'add'])
        original = sample_library.catalog(self.root)['samples']
        self.assertEqual(original['Ctrl1']['target'], 'IgG')
        self.assertEqual(original['Sample-1']['suggested_control'], 'Ctrl1')
        self.assertEqual(original['Sample-1']['condition'], 'a,b')
        self.assertEqual(self.work.sample_context('Sample-1')['control_id'], '')
        self.assertFalse(self.work.sample_context('Sample-1')['confirmed'])
        self.assertFalse(sample_library.confirmations(self.work))
        self.assertFalse(self.work.runs)
        with patch.object(sample_import, 'write_private') as write:
            self.assertEqual([c['action'] for c in self.apply(source)['changes']], ['unchanged', 'unchanged'])
            write.assert_not_called()
        update = {'text': 'sample_id\tbatch\talias\ttarget\nSample-1\t\t新标签\t'}
        self.apply(update)
        self.assertEqual(sample_library.catalog(self.root)['samples']['Sample-1'],
                         {**original['Sample-1'], 'alias': '新标签'})
        if os.name != 'nt':
            self.assertEqual(self.path.stat().st_mode & 0o077, 0)

    def test_stale_or_changed_preview_cannot_commit_and_batch_is_atomic(self):
        previous = self.preview(self.sample)
        other = {'sample': {**self.sample['sample'], 'sample_id': 'Sample-2'}}
        with self.assertRaisesRegex(ValueError, '重新预览'):
            self.apply(other, previous)
        self.apply(other)
        current = self.path.read_bytes()
        with self.assertRaisesRegex(ValueError, '重新预览'):
            self.apply(self.sample, previous)
        for text in ['x,E101,X\nX,E101,Y', 'new,E101,X\nx,,', 'sample-2,E100,Y', 'a,E100,ok\n../b,E100,error']:
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.apply({'text': 'sample_id,batch,target\n' + text})
            self.assertEqual(self.path.read_bytes(), current)
        with self.assertRaisesRegex(ValueError, '角色'):
            self.apply({'sample': {'sample_id': 'Sample-2', 'role': 'IgG'}})

    def test_binds_existing_design_protects_verification_and_retains_extra_sheet_fields(self):
        self.apply(self.sample)
        catalog = sample_library.catalog(self.root)
        catalog.update(source='original.xlsx', unmapped=[{'alias': 'other'}])
        catalog['samples']['Sample-1'].update(row=6, protocol='untouched', supplemental=False)
        self.path.write_text(json.dumps(catalog))
        before = self.work.sample_context('Sample-1')
        changes = dict(values={'group': 'G1', 'biological_replicate': 'R1'}, keep_images=[], new_images=[],
                       revision=before['revision'], confirmed=['biological_replicates', 'target_antibody'])
        verified = self.work.sample_context('Sample-1', changes=changes)
        for key, val in [('batch', 'E101'), ('group', 'new'), ('target', 'Other'), ('antibody', 'Other')]:
            with self.subTest(field=key), self.assertRaises(ValueError):
                self.apply({'sample': {'sample_id': 'Sample-1', key: val}})
        self.apply({'sample': {'sample_id': 'Sample-1', 'alias': '更正编号'}})
        updated = sample_library.catalog(self.root)
        self.assertEqual(updated['unmapped'], catalog['unmapped'])
        self.assertEqual(updated['samples']['Sample-1']['protocol'], 'untouched')
        self.assertEqual(self.work.sample_context('Sample-1')['revision'], verified['revision'])
        self.assertEqual(len(sample_library.confirmations(self.work)), 1)

    def test_no_mispaired_control_or_untrusted_directory(self):
        self.apply(self.sample)
        for extra in [dict(control_id='Sample-1'),dict(control_id='SAMPLE-1'),dict(control_id='New'),
                      dict(data_directory='../other'),dict(data_directory='/a/../b'),dict(data_directory='https://no')]:
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                self.apply({'sample': {**self.sample['sample'], 'sample_id': 'New', **extra}})
        self.apply({'sample': {'sample_id': 'Sample-1', 'control_id': 'Ctrl'}})
        with self.assertRaisesRegex(ValueError, '拟配对'):
            self.apply({'sample': {**self.sample['sample'], 'sample_id': 'Ctrl'}})

    def test_xlsx_first_sheet_shared_strings_sparse_rows_and_gb18030(self):
        self.apply(workbook(link='/xl/worksheets/sheet3.xml'))
        self.assertEqual(sample_library.catalog(self.root)['samples']['Example']['target'], 'H3K4')
        source = {'file': base64.b64encode('测序名,批次,靶点\r\n二,批次,未知'.replace('二,批次','S2,E2').encode('gb18030')).decode()}
        self.apply(source)
        self.assertEqual(sample_library.catalog(self.root)['samples']['S2']['target'], '未知')

    def test_invalid_workbooks_formulas_limits_and_unknown_fields_fail_closed(self):
        invalid = [workbook(extra='<c r="E2"><f>1+1</f><v>2</v></c>'), workbook(shared=False),
                   workbook(link='file:///etc/invalid'), workbook(link='../sheet3.xml'),
                   {'file': '???'}, {'file': base64.b64encode(b'PK\x03\x04bad').decode()},
                   {'text': '测序名,角色,role\nS,IgG,IgG'}, {'text': '测序名,错误列名\nS,x'},
                   {'text': '测序名,角色\n' + 'S,IgG\n'*1001}, {'text': 'x'*(1+1024*1024)},
                   {'sample': dict(sample_id='X'*100, batch='E1', target='test')},
                   {'sample': dict(sample_id='X', batch='E1', command='anything')}]
        for i, source in enumerate(invalid):
            with self.subTest(i=i), self.assertRaises(ValueError):
                self.preview(source)
        self.assertFalse(self.path.exists())
